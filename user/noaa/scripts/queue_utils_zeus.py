#!/usr/bin/env python
# -*- coding: utf-8 -*-

import os, sys
sys.dont_write_bytecode = True

this_file_dir = os.path.dirname(os.path.realpath(__file__))
base_script_path = os.path.join(this_file_dir, '..', '..', '..', 'base', 'scripts')
sys.path.append(base_script_path)

from job_utils import CommonJobOps, LogFile, logging, InterruptHandler

import subprocess, rc, time
import xml.etree.cElementTree as ET
from datetime import datetime
from netCDF4 import Dataset

class PBS_Utils(LogFile):

    def __init__(self):
        self.QSTAT_OK = 0 # the return code of qstat when it doesn't have a problem
        self.QSTAT_INVALID_JOBID =  153 # the return code of qstat when it is queried with an invalid Job ID
        self.QSTAT_TIMEOUT_STATUS = -11 # 'qstat -f' returns a field called exit_status with this value if a job times out ('exit_status = -11')

    def deleteJob(self, job_id):
        p = subprocess.Popen(['qdel', job_id], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        out_string, err_string = p.communicate()
        if p.returncode != self.QSTAT_OK:
            logging.error('Error deleting job %s'%job_id)
            return False
        else:
            return True

    def getXML(self, job_id, t_sleep=60, num_tries=10):
        qstat_ok = False
        i_try = 0
        while (not qstat_ok) and (i_try < num_tries):
            p = subprocess.Popen(['qstat', '-x', job_id], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            out_string, err_string = p.communicate()
            i_try += 1
            # Sometimes -- more often than I'd like -- torque crashes on Zeus, so qstat returns
            # nothing or garbage. I don't really know if qstat returns a non-zero error code in
            # those cases, but I can always hope, can't I? So unless qstat returns zero, do not
            # try to parse its output. O God of Thunder, you leave much to be desired!
            if p.returncode == self.QSTAT_OK:
                qstat_ok = True
            elif p.returncode == self.QSTAT_INVALID_JOBID:
                logging.error('Job %s does not exist, probably died and forgot to tell me (totally normal on RDHPCS)'%job_id)
                logging.error('Interrupting job chain')
                raise ValueError('Job %s does not exist'%job_id)
            else:
                logging.error('qstat on job %s failed with status %i, %i tries left'%(job_id, p.returncode, num_tries-i_try))
                time.sleep(t_sleep)

        if qstat_ok:
            xml_tree = ET.fromstring(out_string)
            return xml_tree
        else:
            raise ValueError("Job ID %s does not exist"%job_id)

    def jobExists(self, job_id):
        p = subprocess.Popen(['qstat', '-x', job_id], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        out_string, err_string = p.communicate()

        if p.returncode == self.QSTAT_OK:
            xml_tree = self.getXML(job_id)
            qstat_ok = not self.checkJobDone(xml_tree)
        elif p.returncode == self.QSTAT_INVALID_JOBID:
            qstat_ok = False
        else:
            logging.error('qstat returned error code %i on job %s, do not know what that means'%(p.returncode, job_id))
            qstat_ok = False

        return qstat_ok

    def checkJobDone(self, xml_tree):
        job_state = xml_tree.find('Job').find('job_state')
        return (job_state.text == 'C')

    def pbsExitStatus(self, xml_tree):
        exit_status = xml_tree.find('Job').find('exit_status')
        exit_status = int(exit_status.text)
        return exit_status

    def checkJobTimeout(self, xml_tree):
        exit_status = self.pbsExitStatus(xml_tree)
        return not (exit_status == self.QSTAT_TIMEOUT_STATUS)

    def getQueueTime(self, xml_tree):
        # When was the job queued?
        qtime = xml_tree.find('Job').find('qtime')
        qtime = datetime.fromtimestamp(int(qtime.text))
        # When did it start running?
        start_time = xml_tree.find('Job').find('start_time')
        start_time = datetime.fromtimestamp(int(start_time.text))
        queued_time = start_time - qtime
        return queued_time

    def getRunTime(self, xml_tree):
        # When did the job start running?
        start_time = xml_tree.find('Job').find('start_time')
        start_time = datetime.fromtimestamp(int(start_time.text))
        # When did it end?
        comp_time = xml_tree.find('Job').find('comp_time')
        comp_time = datetime.fromtimestamp(int(comp_time.text))
        run_time = comp_time - start_time
        return run_time

class Qsub(PBS_Utils, CommonJobOps):

    def __init__(self, rc_file, start_time, end_time, subdir_tag=''):
        PBS_Utils.__init__(self)
        self.rcf = rc.RcFile(rc_file)
        self.start_time = start_time
        self.end_time = end_time
        self.subdir_tag = subdir_tag
        self.substituteTimes()
        self.rcf.replace('output.dir', self.putTag(self.rcf.get('output.dir'), False))
        self.rcf.replace('PyShell.em.filename', self.putTag(self.rcf.get('PyShell.em.filename'), True))
        # Add a log file
        output_dir = self.rcf.get('output.dir')
        if not os.path.isdir(output_dir):
            os.makedirs(output_dir)
        logfile_name = os.path.join(output_dir, 'tm5var4d.log')
        self.setLogFile(logfile_name)
        self.job_submit_cmd = self.rcf.get('queue')
        self.job_modifier = self.rcf.get('queue.%s.job_modifier'%self.job_submit_cmd)

    def emailSender(self):
        default_sender = '%s@%s'%(os.environ['USER'], os.environ['HOSTNAME'])
        sender = self.rcf.get('my.email.sender', default=default_sender)
        return sender

    def emailRecipient(self):
        return self.rcf.get('queue.%s.option.M'%self.job_submit_cmd).split(',')

    def SMTP_Server(self):
        server = self.rcf.get('my.smtp.server', default='localhost')
        return server

    def checker_file(self, mode, iter):
        file_name = 'checker_jobfile_%s_%03i.jb'%(mode, iter)
        return os.path.join(self.rcf.get('output.dir'), 'jb', file_name)

    def makeCheckerScript(self, job_id, qsub_file, check_file):
        # Create a job script that only runs if main_job_id has timed out. If it has timed out, this script should
        # resubmit the previous job, and resubmit itself as well.

        qsub_lines = ['#!/bin/bash --login\n\n']
        # For the checker script we do not need too many options. List the options which should be read from the rc file.
        all_options = ['A', 'q', 'j', 'M']
        # Read these options from the rc file
        for option in all_options:
            opt_key = 'queue.qsub.option.%s'%option
            opt_string = self.rcf.get(opt_key)
            qsub_lines.append('#PBS -%s %s\n'%(option, opt_string))

        # The standard error and output files will be different
        stdout_file = os.path.join(self.rcf.get('output.dir'), 'jb', 'checker_job.out')
        stderr_file = os.path.join(self.rcf.get('output.dir'), 'jb', 'checker_job.err')
        qsub_lines.append('#PBS -o %s\n'%stdout_file)
        qsub_lines.append('#PBS -e %s\n'%stderr_file)

        # Resource list is very minimal
        qsub_lines.append('#PBS -l nodes=1:ppn=1,walltime=60\n')

        # Only send mail in case of an error
        qsub_lines.append('#PBS -m f\n')

        qsub_lines.append('\n')
        # Invoke the checker script, which resides in the same folder as this module
        module_path = os.path.dirname(os.path.abspath(__file__))
        script_name = os.path.join(module_path, 'check_job_and_resubmit.py')
        cmd_line = '%s --jobscript %s --checker %s %s'%(script_name, qsub_file, check_file, job_id)
        qsub_lines.append('%s\n'%cmd_line)

        return qsub_lines

    def makeJobScript(self, run_mode, cmd_line, iter_num=0, **pbs_args):
        # run_mode should be 'adj' or 'fwd' or 'done'
        if run_mode in ['fwd', 'adj']:
            run_step = 'run'
        elif run_mode in ['done']:
            run_step = 'done'
        elif run_mode in ['restart', 'setup']:
            run_step = 'init'
        else:
            logging.error('Invalid run_mode passed to makeJobScript : %s'%run_mode)
            raise

        qcmd = self.job_submit_cmd # 'qsub'
        job_mod = self.job_modifier # '#PBS'

        # First put the standard output and error files in the output folder
        stdout_basename = 'stdout.%03i.%s'%(iter_num, run_mode)
        stdout_file = os.path.join(self.rcf.get('output.dir'), 'jb', stdout_basename)
        self.rcf.replace('queue.%s.option.o'%qcmd, stdout_file)
        stderr_basename = 'stderr.%03i.%s'%(iter_num, run_mode)
        stderr_file = os.path.join(self.rcf.get('output.dir'), 'jb', stderr_basename)
        self.rcf.replace('queue.%s.option.e'%qcmd, stderr_file)

        # Create symlinks called 'stdout.latest' and 'stderr.latest' to these files
        stdout_sym = os.path.join(self.rcf.get('output.dir'), 'jb', 'stdout.latest')
        if os.path.exists(stdout_sym) or os.path.islink(stdout_sym):
            os.remove(stdout_sym)
        os.symlink(stdout_basename, stdout_sym)
        stderr_sym = os.path.join(self.rcf.get('output.dir'), 'jb', 'stderr.latest')
        if os.path.exists(stderr_sym) or os.path.islink(stderr_sym):
            os.remove(stderr_sym)
        os.symlink(stderr_basename, stderr_sym)

        # Delete the log files, if they exist
        if os.path.exists(stdout_file):
            os.remove(stdout_file)
        if os.path.exists(stderr_file):
            os.remove(stderr_file)

        # Now give the job a good name. I used to have names such as tm5-fwd-2009040400-2011050600, but in a long
        # list of jobs, that does not tell me squat. So I will make a name 'project_name-run_mode'.
        self.rcf.replace('queue.%s.option.N.%s'%(qcmd, run_step), '%s-%s-%s-%s-%i'%\
            (self.rcf.get('my.tracer.name'), self.rcf.get('my.zoom'), self.rcf.get('my.project'), run_mode, iter_num))

        # Get a list of all options. For each option, check whether this option is defined specifically for this
        # run step. If not, then fill the option in from the generic list.
        # First a list of all options, currently 'A d q r j W m M o e v l N'
        all_options = self.rcf.get('queue.%s.options.default'%qcmd).split()
        job_lines = ['#!/bin/bash --login\n\n']
        # The argument pbs_args may contain a sequence of key=value pairs to override the PBS arguments specified
        # in the rc file. For example, say the rc file contains the specification 'queue.qsub.option.A : co2'. Normally,
        # this would result in a '#PBS -A co2' line in the job file. However, if we pass 'A=ch4' in pbs_args, then the
        # job file will have '#PBS -A ch4' instead.
        for option in all_options:
            opt_key = 'queue.%s.option.%s.%s'%(qcmd, option, run_step)
            if not self.rcf.has_key(opt_key):
                opt_key = 'queue.%s.option.%s'%(qcmd, option)
            opt_string = self.rcf.get(opt_key)

            if option in pbs_args:
                opt_string = pbs_args[option]

            job_lines.append('%s -%s %s\n'%(job_mod, option, opt_string))

        job_lines.append('\n')

        # Insert any additional text necessary
        machine_name = self.rcf.get('my.machine')
        header_key = 'queue.%s.%s.job.header.file'%(qcmd, machine_name)
        if self.rcf.has_key(header_key):
            file_name = self.rcf.get(header_key)
            job_lines.append('# header inserted from %s\n'%file_name)
            with open(file_name, 'r') as hfid:
                for line in hfid.readlines():
                    job_lines.append(line)
            job_lines.append('\n')

        job_lines.append('%s\n'%cmd_line)

        # Any footer/epilogue lines?
        footer_key = 'queue.%s.%s.job.footer.file'%(qcmd, machine_name)
        if self.rcf.has_key(footer_key):
            job_lines.append('\n')
            file_name = self.rcf.get(footer_key)
            job_lines.append('# footer inserted from %s\n'%file_name)
            with open(file_name, 'r') as hfid:
                for line in hfid.readlines():
                    job_lines.append(line)

        return job_lines

    def submitJob(self, job_command, t_sleep=60, num_tries=10):
        # Like waitForJob, except that it does not wait

        job_submitted = False
        i_try = 0
        while (not job_submitted) and (i_try <= num_tries):
            p = subprocess.Popen(job_command, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            out_string, err_string = p.communicate()
            i_try = i_try + 1
            if p.returncode == self.QSTAT_OK:
                job_submitted = True
            else:
                logging.error('qsub failed with error :: %s'%err_string.strip())
                time.sleep(t_sleep)

        if job_submitted:
            job_id = out_string.strip() # will be something like '44556932.bqs1.zeus.fairmont.rdhpcs.noaa.gov'
            # On theia, we need to strip everything except the numeric part because torque sucks. On other systems, it doesn't hurt.
            job_id = job_id.split('.')[0]
            logging.debug('Job ID : %s'%job_id)
            self.submitted_jobid = job_id # Will be accessed to create the checker script

        return job_submitted

    def waitForJob(self, job_command, ok_file, t_sleep=60, auto_resubmit=True):
        # The 'job_command' is of the form ['qsub', 'some_pbs_job_file.jb']
        if ok_file != None:
            if os.path.exists(ok_file):
                os.remove(ok_file)

        #state_exp = re.compile('job_state')
        job_successful = False

        with InterruptHandler() as check_break:

            # The loop below will keep submitting the job to queue until it finishes without timing out
            # (Terrible hack for Zeus, I know...)
            while not job_successful:
                # Execute a qsub command, wait for the job to finish, then check if an OK-file exists
                # Sometimes even qsub fails on Zeus (nothing on that blasted system will surprise me any more!)
                # So we need to poll the qsub command as well, until it succeeds.
                job_submitted = False
                while not job_submitted:
                    p = subprocess.Popen(job_command, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
                    out_string, err_string = p.communicate()
                    if p.returncode == self.QSTAT_OK:
                        job_submitted = True
                    else:
                        logging.error('qsub failed with error :: %s'%err_string.strip())
                        time.sleep(t_sleep)

                job_id = out_string.strip() # will be something like '44556932.bqs1.zeus.fairmont.rdhpcs.noaa.gov'
                # On theia, we need to strip everything except the numeric part because torque sucks. On other systems, it doesn't hurt.
                job_id = job_id.split('.')[0]
                logging.info('Job ID : %s'%job_id)
                job_done = False

                while not job_done:
                    xml_tree = self.getXML(job_id)
                    job_done = self.checkJobDone(xml_tree)
                    time.sleep(t_sleep)

                    if check_break.interrupted: # SIGINT received
                        p = subprocess.Popen(['qdel', job_id], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
                        out_string, err_string = p.communicate()
                        if len(err_string.strip()) > 0 or (p.returncode > 0):
                            logging.error('Error deleting job %s'%job_id)
                            logging.error('Error from qdel: %s'%err_string.strip())
                            logging.error('qdel returned with exit code %i'%p.returncode)
                        else:
                            logging.warn('Job %s deleted, exiting ...'%job_id)
                        return False

                # Once a job is done, print the queued time and run time for diagnostic
                queue_time = self.formatTimeDelta(self.getQueueTime(xml_tree))
                run_time = self.formatTimeDelta(self.getRunTime(xml_tree))
                logging.info('Job %s queued for %s, completed in %s'%(job_id, queue_time, run_time))

                # At this point, qstat has returned a 'C' as the job state, but that could equally well be due to the
                # job timing out,  a common occurrence on zeus thanks to the overloaded lustre metadata server. Check
                # if the job timed out; if not, set job_successful to True.
                #job_successful = self.checkTimeout(out_lines)
                job_successful = self.checkJobTimeout(xml_tree)
                if not job_successful:
                    logging.error("Job %s timed out\n"%job_id)

                # Not all jobs should be automatically resubmitted. If auto_resubmit has been set to False (might be the case
                # for a forward run), do not resubmit to queue even if the job timed out. So if auto_resubmit is False, force
                # job_successful to be True. If auto_resubmit is True, job_successful should retain its value.
                job_successful = job_successful or (not auto_resubmit)

            if ok_file != None:
                if not os.path.isfile(ok_file):
                    logging.error("OK file %s not found\n"%ok_file)
                    logging.error("Job %s did not complete successfully\n"%job_id)
                    return False
        return True

    def numEigVecs(self):
        # Return the number of converged eigenvectors
        output_dir = self.rcf.get('output.dir')
        state_file = os.path.join(output_dir, 'state_trajectory.nc4')
        with Dataset(state_file, 'r') as fid:
            n_eigen = len(fid.dimensions['n_eigen'])
        return n_eigen

# Define aliases to import from other scripts
JobUtils = PBS_Utils
JobSub = Qsub
