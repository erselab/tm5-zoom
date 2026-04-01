#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, rc, os
sys.dont_write_bytecode = True
if sys.version_info <= rc.MIN_PYTHON_VERSION:
    raise RuntimeError(rc.PYTHON_VERSION_ERROR)

this_file_dir = os.path.dirname(os.path.realpath(__file__))
base_script_path = os.path.join(this_file_dir, '..', '..', '..', 'base', 'scripts')
sys.path.append(base_script_path)

from job_utils import CommonJobOps, LogFile, logging

import subprocess, time
from datetime import datetime
from collections import OrderedDict

class PBS_Utils(LogFile):

    def __init__(self):
        self.QSTAT_OK = 0 # the return code of qstat when it doesn't have a problem
        self.QSTAT_INVALID_JOBID =  153 # the return code of qstat when it is queried with an invalid Job ID
        self.QSTAT_TIMEOUT_STATUS = 265 # 'qstat -f' returns a field called exit_status with this value if a job times out ('exit_status = -11')

    def deleteJob(self, job_id):
        p = subprocess.Popen(['qdel', job_id], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        out_string, err_string = p.communicate()
        if p.returncode != self.QSTAT_OK:
            logging.error('Error deleting job %s'%job_id)
            return False
        else:
            return True

    def getJobSpecs(self, job_id):
        p = subprocess.Popen(['qstat', '-x', '-f', job_id], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        out_string, err_string = p.communicate()
        if not p.returncode == self.QSTAT_OK:
            raise ValueError("qstat on job ID %s failed"%job_id)

        out_lines = [s.strip() for s in bytes.decode(out_string).split('\n')]
        job_dict = {}
        for out_line in out_lines:
            try:
                k,v = out_line.split(' = ')
                job_dict[k.strip()] = v.strip()
            except ValueError:
                pass

        return job_dict

    def jobExists(self, job_id):
        p = subprocess.Popen(['qstat', '-x', '-f', job_id], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        out_string, err_string = p.communicate()

        if p.returncode == self.QSTAT_OK:
            job_dict = self.getJobSpecs(job_id)
            qstat_ok = not self.checkJobDone(job_dict)
        elif p.returncode == self.QSTAT_INVALID_JOBID:
            qstat_ok = False
        else:
            logging.error('qstat returned error code %i on job %s, do not know what that means'%(p.returncode, job_id))
            qstat_ok = False

        return qstat_ok

    def checkJobDone(self, job_dict):
        return (job_dict['job_state'] == 'F')

    def pbsExitStatus(self, job_dict):
        exit_status = job_dict['Exit_status']
        exit_status = int(exit_status.text)
        return exit_status

    def checkJobTimeout(self, job_dict):
        exit_status = self.pbsExitStatus(job_dict)
        return not (exit_status == self.QSTAT_TIMEOUT_STATUS)

    def getQueueTime(self, job_dict):
        # When was the job queued?
        qtime = int(job_dict['qtime'].split()[0])
        qtime = datetime.fromtimestamp(qtime)
        # When did it start running?
        start_time = int(job_dict['stime'].split()[0])
        start_time = datetime.fromtimestamp(start_time)
        queued_time = start_time - qtime
        return queued_time

    def getRunTime(self, job_dict):
        # When did the job start running?
        start_time = int(job_dict['stime'].split()[0])
        start_time = datetime.fromtimestamp(int(start_time.text))
        # When did it end?
        end_time = int(job_dict['mtime'].split()[0])
        end_time = datetime.fromtimestamp(end_time)
        run_time = end_time - start_time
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

    def modifyResList(self, run_mode, qsub_flag, **res_dict):
        # Modify the arguments to 'qsub -qsub_flag A=B,C=D,E=F:G=H,...'
        # run_mode should be 'adj' or 'fwd' or 'done'
        if run_mode in ['fwd', 'adj']:
            run_step = 'run'
        elif run_mode in ['done']:
            run_step = 'done'
        elif run_mode in ['restart', 'setup', 'dep']:
            run_step = 'init'
        else:
            logging.error('Invalid run_mode passed to modifyResList : %s'%run_mode)
            raise

        qcmd = self.job_submit_cmd
        opt_key = 'queue.%s.option.%s.%s'%(qcmd, qsub_flag, run_step)
        if opt_key not in self.rcf:
            opt_key = 'queue.%s.option.%s'%(qcmd, qsub_flag)
        opt_string = self.rcf.get(opt_key)

        # Take a complicated resource list specification such as
        # select=1:ncpus=20:model=ivy:ompthreads=20,walltime=43200,site=needed=/home1+/nobackupp18
        option_groups = [s.strip() for s in opt_string.split(',')]
        # now option_groups is ['select=1:ncpus=20:model=ivy:ompthreads=20', 'walltime=43200', 'site=needed=/home1+/nobackupp18']
        option_dict = OrderedDict()
        for option_group in option_groups:
            option_dict[option_group] = OrderedDict()
            res_spec = [s.strip() for s in option_group.split(':')]
            # e.g., res_spec = ['select=1', 'mpiprocs=2', 'ompthreads=12', 'model=ivy']
            # or, res_spec = ['walltime=14400']
            # or, res_spec = ['site=needed=/home1+/nobackupp18']
            for spec in res_spec:
                num_equal_signs = spec.count('=')
                if num_equal_signs == 1:
                    k,v = spec.split('=')
                    if k in res_dict:
                        v = res_dict[k]
                    option_dict[option_group][k] = v
                    # e.g., option_dict['select=1:mpiprocs=2:ompthreads=12:model=ivy'] = \
                    #    {'select': '1', 'mpiprocs': '1', 'ompthreads': '24', 'model': 'ivy'}
                    # if we have just modified mpiprocs and ompthreads
                else: # because we can have weird resource request lines such as select=1:ncpus=20:model=ivy:ompthreads=20,walltime=43200,site=needed=/home1+/nobackupp18
                    pieces = spec.split('=')
                    k = pieces[0]
                    v = '='.join(pieces[1:])
                    if k in res_dict:
                        v = res_dict[k]
                    option_dict[option_group][k] = v

        # Now reconstruct the entire resource list
        res_list = []
        for opt_grp,options in option_dict.items():
            grp_list = []
            for k,v in options.items():
                grp_list.append('%s=%s'%(k,v))
            grp_list = ':'.join(grp_list)
            res_list.append(grp_list)
        res_list = ','.join(res_list)

        return res_list

    def makeJobScript(self, run_mode, cmd_line, iter_num=0, **pbs_args):
        # run_mode should be 'adj' or 'fwd' or 'done'
        if run_mode in ['fwd', 'adj']:
            run_step = 'run'
        elif run_mode in ['done']:
            run_step = 'done'
        elif run_mode in ['restart', 'setup']:
            run_step = 'init'
        elif run_mode in ['dep']:
            run_step = 'dep'
        else:
            logging.error('Invalid run_mode passed to makeJobScript : %s'%run_mode)
            raise

        qcmd = self.job_submit_cmd # 'qsub'
        job_mod = self.job_modifier # '#PBS'

        # First put the standard output and error files in the output folder
        stdout_basename = 'stdout.%03i.%s'%(iter_num, run_mode)
        stderr_basename = 'stderr.%03i.%s'%(iter_num, run_mode)
        stdout_file = os.path.join(self.rcf.get('output.dir'), 'jb', stdout_basename)
        stderr_file = os.path.join(self.rcf.get('output.dir'), 'jb', stderr_basename)
        # If the STDERR and STDOUT are to be joined, we only specify the output
        join_opt = self.rcf.get('queue.%s.option.j'%qcmd, default='n')
        join_opt = self.rcf.get('queue.%s.option.j.%s'%(qcmd,run_step), default=join_opt)
        if join_opt == 'n':
            self.rcf.replace_add('queue.%s.option.o'%qcmd, stdout_file)
            self.rcf.replace_add('queue.%s.option.e'%qcmd, stderr_file)
        elif join_opt == 'oe':
            self.rcf.replace_add('queue.%s.option.o'%qcmd, stdout_file)
        elif join_opt == 'eo':
            self.rcf.replace_add('queue.%s.option.e'%qcmd, stderr_file)

        # Create symlinks called 'stdout.latest' and 'stderr.latest' to these files
        if join_opt in ['n', 'oe']:
            stdout_sym = os.path.join(self.rcf.get('output.dir'), 'jb', 'stdout.latest')
            if os.path.exists(stdout_sym) or os.path.islink(stdout_sym):
                os.remove(stdout_sym)
            os.symlink(stdout_basename, stdout_sym)
        if join_opt in ['n', 'eo']:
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
        # list of jobs, that does not tell me squat. So I will add the project and tracer names.
        if len(self.subdir_tag) > 0:
            new_job_name = '%s-%s-%s-%s-%s-%s-%i'%(
                self.rcf.get('my.tracer.name'), self.rcf.get('my.zoom'), self.rcf.get('my.project'),
                self.start_time.strftime('%Y%m%d'), self.subdir_tag, run_mode, iter_num)
        else:
            new_job_name = '%s-%s-%s-%s-%s-%i'%(
                self.rcf.get('my.tracer.name'), self.rcf.get('my.zoom'), self.rcf.get('my.project'),
                self.start_time.strftime('%Y%m%d'), run_mode, iter_num)
        self.rcf.replace_add('queue.%s.option.N.%s'%(qcmd, run_step), new_job_name)

        # Get a list of all options. For each option, check whether this option is defined specifically for this
        # run step. If not, then fill the option in from the generic list.
        # First a list of all options, currently 'q r j W m M v l N'
        all_options = self.rcf.get('queue.%s.options.default'%qcmd).split()
        qsub_lines = ['#!/bin/bash --login\n\n']
        # The argument pbs_args may contain a sequence of key=value pairs to override the PBS arguments specified
        # in the rc file. For example, say the rc file contains the specification 'queue.qsub.option.A : co2'. Normally,
        # this would result in a '#PBS -A co2' line in the job file. However, if we pass 'A=ch4' in pbs_args, then the
        # job file will have '#PBS -A ch4' instead.
        for option in all_options:
            opt_key = 'queue.%s.option.%s.%s'%(qcmd, option, run_step)
            if opt_key not in self.rcf:
                opt_key = 'queue.%s.option.%s'%(qcmd, option)
            opt_string = self.rcf.get(opt_key, default='')

            if option in pbs_args:
                opt_string = pbs_args[option]

            # Don't add blank options
            if len(opt_string.strip()) > 0:
                qsub_lines.append('%s -%s %s\n'%(job_mod, option, opt_string))

        qsub_lines.append('\n')

        # Insert any additional text necessary
        machine_name = self.rcf.get('my.machine')
        header_key = 'queue.%s.%s.job.header.file'%(qcmd, machine_name)
        if header_key in self.rcf:
            file_name = self.rcf.get(header_key)
            qsub_lines.append('# header inserted from %s\n'%file_name)
            with open(file_name, 'r') as hfid:
                for line in hfid.readlines():
                    qsub_lines.append(line)
            qsub_lines.append('\n')

        qsub_lines.append('%s\n'%cmd_line)

        # Any footer/epilogue lines?
        footer_key = 'queue.%s.%s.job.footer.file'%(qcmd, machine_name)
        if footer_key in self.rcf:
            qsub_lines.append('\n')
            file_name = self.rcf.get(footer_key)
            qsub_lines.append('# footer inserted from %s\n'%file_name)
            with open(file_name, 'r') as hfid:
                for line in hfid.readlines():
                    qsub_lines.append(line)

        return qsub_lines

    def submitJob(self, job_command, t_sleep=60, num_tries=10):
        # Like waitForJob, except that it does not wait

        job_submitted = False
        i_try = 0
        while (not job_submitted) and (i_try <= num_tries):
            p = subprocess.Popen(job_command, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            out_string, err_string = p.communicate()
            out_string = bytes.decode(out_string)
            err_string = bytes.decode(err_string)

            i_try = i_try + 1
            if p.returncode == self.QSTAT_OK:
                job_submitted = True
            else:
                logging.error('qsub failed with error :: %s'%err_string.strip())
                time.sleep(t_sleep)

        if job_submitted:
            job_id = out_string.strip() # will be something like '592421.pbspl1.nas.nasa.gov'
            logging.debug('Job ID : %s'%job_id)
            self.submitted_jobid = job_id # Store it for later use

        return job_submitted

# Define aliases to import from other scripts
JobUtils = PBS_Utils
JobSub = Qsub
