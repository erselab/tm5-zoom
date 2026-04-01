#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, rc
sys.dont_write_bytecode = True
if sys.version_info <= rc.MIN_PYTHON_VERSION:
    raise RuntimeError(rc.PYTHON_VERSION_ERROR)

import os

this_file_dir = os.path.dirname(os.path.realpath(__file__))
base_script_path = os.path.join(this_file_dir, '..', '..', '..', 'base', 'scripts')
sys.path.append(base_script_path)

from job_utils import CommonJobOps, LogFile, logging

import subprocess, time

from datetime import datetime, timedelta

class SLURM_Utils(LogFile):

    def __init__(self):
        super(SLURM_Utils, self).__init__()
        self.SLURM_OK = 0
        self.SLURM_INVALID_JOBID = 1
        self.squeue_fields = ['%.40j', '%.3t', '%.30S', '%.30V', '%.20L', '%.20M', '%.20l']
        self.slurm_output_chars = {'j': 'name', 't': 'statecompact', 'S': 'starttime', 'V': 'submittime',
            'L': 'timeleft', 'M': 'timeused', 'l': 'timelimit'}
        self.squeue_command = ['squeue', '-h', '-o', ''.join(self.squeue_fields)]

    def parseJobInfo(self, job_id):
        # Given a job ID, return info about the job
        squeue_cmd = self.squeue_command + ['-j', '%s'%job_id]
        p = subprocess.Popen(squeue_cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        out_string, err_string = p.communicate()

        if p.returncode != self.SLURM_OK:
            logging.error('Error querying job %s'%job_id)
            raise RuntimeError

        # in python 3, out_string is a byte string
        out_string = bytes.decode(out_string)

        ret_dict = {}
        for field_name_width in self.squeue_fields:
            field_width_char = field_name_width[2:]
            field_width = int(field_width_char[:-1])
            field_char = field_width_char[-1]
            field_name = self.slurm_output_chars[field_char]

            atom = out_string[:field_width].strip()
            ret_dict[field_name] = atom
            out_string = out_string[field_width:]

        # Now convert to datetime objects and timedelta objects
        ret_dict['submittime'] = datetime.strptime(ret_dict['submittime'], '%Y-%m-%dT%H:%M:%S')
        try:
            ret_dict['starttime'] = datetime.strptime(ret_dict['starttime'], '%Y-%m-%dT%H:%M:%S')
            ret_dict['queuetime'] = ret_dict['starttime'] - ret_dict['submittime']
        except ValueError:
            ret_dict['queuetime'] = datetime.now() - ret_dict['submittime']

        dt = ret_dict['timeleft'].split('-')
        if len(dt) > 1:
            days = int(dt[0])
        else:
            days = 0
        atoms = dt[-1].split(':')
        if len(atoms) > 2:
            hh = int(atoms[0])
            mm = int(atoms[1])
            ss = int(atoms[2])
        else:
            hh = 0
            mm = int(atoms[0])
            ss = int(atoms[1])
        ret_dict['timeleft'] = timedelta(days=days, hours=hh, minutes=mm, seconds=ss)

        dt = ret_dict['timeused'].split('-')
        if len(dt) > 1:
            days = int(dt[0])
        else:
            days = 0
        atoms = dt[-1].split(':')
        if len(atoms) > 2:
            hh = int(atoms[0])
            mm = int(atoms[1])
            ss = int(atoms[2])
        else:
            hh = 0
            mm = int(atoms[0])
            ss = int(atoms[1])
        ret_dict['timeused'] = timedelta(days=days, hours=hh, minutes=mm, seconds=ss)

        return ret_dict

    def deleteJob(self, job_id):
        p = subprocess.Popen(['scancel', job_id], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        out_string, err_string = p.communicate()
        if p.returncode != self.SLURM_OK:
            logging.error('Error deleting job %s'%job_id)
            return False
        else:
            return True

    def jobExists(self, job_id):
        p = subprocess.Popen(['squeue', '-j', job_id], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        out_string, err_string = p.communicate()

        if p.returncode == self.SLURM_OK:
            slurm_ok = True
        elif p.returncode == self.SLURM_INVALID_JOBID:
            slurm_ok = False
        else:
            logging.error('squeue returned error code %i on job %s, do not know what that means'%(p.returncode, job_id))
            slurm_ok = False

        return slurm_ok

    def getQueueTime(self, job_id):
        job_dict = self.parseJobInfo(job_id)
        return job_dict['queuetime']

    def getRunTime(self, job_id):
        job_dict = self.parseJobInfo(job_id)
        return job_dict['timeused']

class Sbatch(SLURM_Utils, CommonJobOps):

    def __init__(self, rc_file, start_time, end_time, subdir_tag=''):
        super(Sbatch, self).__init__()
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
        return self.rcf.get('queue.%s.option.mail-user'%self.job_submit_cmd).split(',')

    def SMTP_Server(self):
        server = self.rcf.get('my.smtp.server', default='localhost')
        return server

    def Make_RSVD_job_script(self, job_step, command_line, **kwargs):
        if job_step in ['setup']:
            job_type = 'serial'
            step_type = 'init'
        elif job_step in ['first_fwd', 'last_fwd', 'last_adj']:
            job_type = 'serial'
            step_type = 'run'
        elif job_step in ['par_fwd', 'par_adj']:
            job_type = 'parallel'
            step_type = 'rsvd'
        elif job_step in ['apos_ensemb']:
            job_type = 'parallel'
            step_type = 'rsvd_mc'
        elif job_step in ['calc_poste', 'collect_iters']:
            job_type = 'serial'
            step_type = 'rsvd_mc'

        qcmd = self.job_submit_cmd # 'sbatch'
        job_mod = self.job_modifier # '#SBATCH'

        if job_type in ['parallel']:
            stdout_file = os.path.join(self.rcf.get('output.dir'), 'jb', 'stdout.%s.%%a'%job_step)
            stderr_file = os.path.join(self.rcf.get('output.dir'), 'jb', 'stderr.%s.%%a'%job_step)
        else:
            stdout_file = os.path.join(self.rcf.get('output.dir'), 'jb', 'stdout.%s'%job_step)
            stderr_file = os.path.join(self.rcf.get('output.dir'), 'jb', 'stderr.%s'%job_step)
        self.rcf.replace_add('queue.%s.option.o'%qcmd, stdout_file)
        self.rcf.replace_add('queue.%s.option.e'%qcmd, stderr_file)

        # Delete the log files, if they exist
        if os.path.exists(stdout_file):
            os.remove(stdout_file)
        if os.path.exists(stderr_file):
            os.remove(stderr_file)

        job_name = '%s-%s-%s-%s'%(self.rcf.get('my.tracer.name'), self.rcf.get('my.zoom'), self.rcf.get('my.project'), job_step)
        self.rcf.replace_add('queue.%s.option.J.%s'%(qcmd, step_type), job_name)

        job_lines = ['#!/bin/bash --login\n\n']

        # Get a list of all options. For each option, check whether this option is defined specifically for this
        # run step. If not, then fill the option in from the generic list.
        all_options = self.rcf.get('queue.%s.options.default'%qcmd).split()
        # Now a list of options for this specific run step
        run_step_options = self.rcf.get('queue.%s.options.%s'%(qcmd, step_type), default='').split()
        for step_option in run_step_options:
            if not step_option in all_options:
                all_options.append(step_option)

        # There can be additional options defined in kwargs which are not in the rc file, add those
        for k in kwargs.keys():
            if not k in all_options:
                all_options.append(k)

        # The argument kwargs may contain a sequence of key=value pairs to override the SLURM arguments specified
        # in the rc file. For example, say the rc file contains the specification 'queue.sbatch.option.A : co2'. Normally,
        # this would result in a '#SBATCH -A co2' line in the job file. However, if we pass 'A=ch4' in kwargs, then the
        # job file will have '#SBATCH -A ch4' instead.
        for option in all_options:
            # if an option has been supplied through kwargs, that overrules the rc file
            if option in kwargs:
                opt_string = kwargs[option]
            else:
                opt_key = 'queue.%s.option.%s.%s'%(qcmd, option, step_type)
                if opt_key not in self.rcf:
                    opt_key = 'queue.%s.option.%s'%(qcmd, option)
                opt_string = self.rcf.get(opt_key, default='')

            # The rc file contains a list of all possible options that may be specified, but not all options are necessary.
            # E.g., if priority is not specified, the system will automatically assign a priority. In that case,
            # opt_string will be a null string, and there is no need to add that to the sbatch options.
            if len(opt_string) > 0:
                # need to distinguish between a long option and a short option
                if len(option) == 1:
                    job_lines.append('%s -%s %s\n'%(job_mod, option, opt_string))
                else:
                    job_lines.append('%s --%s=%s\n'%(job_mod, option, opt_string))

        job_lines.append('\n')

        # Insert any additional text necessary
        machine_name = self.rcf.get('my.machine')
        header_key = 'queue.%s.%s.job.header.file'%(qcmd, machine_name)
        if header_key in self.rcf:
            file_name = self.rcf.get(header_key)
            job_lines.append('# header inserted from %s\n'%file_name)
            with open(file_name, 'r') as hfid:
                for line in hfid.readlines():
                    job_lines.append(line)
            job_lines.append('\n')

        # We should have 1 thread for step collect_iters, and for other steps we can afford to have the
        # default OMP_NUM_THREADS for parallel jobs.
        if job_step not in ['collect_iters', 'calc_poste']:
            omp_threads = self.rcf.get('par.nthread', 'int')
            omp_thread_line = 'export OMP_NUM_THREADS=%i'%omp_threads
            job_lines.append('%s\n'%omp_thread_line)
        if step_type in ['rsvd', 'rsvd_mc']:
            job_lines.append('export TAG=`printf %03d $SLURM_ARRAY_TASK_ID`\n')
        job_lines.append('\n')

        job_lines.append('%s\n'%command_line)

        # Any footer/epilogue lines?
        footer_key = 'queue.%s.%s.job.footer.file'%(qcmd, machine_name)
        if footer_key in self.rcf:
            job_lines.append('\n')
            file_name = self.rcf.get(footer_key)
            job_lines.append('# footer inserted from %s\n'%file_name)
            with open(file_name, 'r') as hfid:
                for line in hfid.readlines():
                    job_lines.append(line)

        return job_lines

    def makeJobScript(self, run_mode, cmd_line, iter_num=0, **kwargs):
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

        # There are some keys in kwargs which are not #SBATCH directives, we need to read and pop them here
        if 'omp_threads' in kwargs:
            omp_threads = kwargs['omp_threads']
            kwargs.pop('omp_threads')
        else:
            omp_threads = None

        qcmd = self.job_submit_cmd # 'sbatch'
        job_mod = self.job_modifier # '#SBATCH'

        # First put the standard output and error files in the output folder
        stdout_basename = 'stdout.%03i.%s'%(iter_num, run_mode)
        stdout_file = os.path.join(self.rcf.get('output.dir'), 'jb', stdout_basename)
        self.rcf.replace_add('queue.%s.option.o'%qcmd, stdout_file)
        stderr_basename = 'stderr.%03i.%s'%(iter_num, run_mode)
        stderr_file = os.path.join(self.rcf.get('output.dir'), 'jb', stderr_basename)
        self.rcf.replace_add('queue.%s.option.e'%qcmd, stderr_file)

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

        # Now give the job a good name that identifies the tracer, start time, iteration and zoom region (among other things)
        if len(self.subdir_tag) > 0:
            new_job_name = '%s-%s-%s-%s-%s-%s-%i'%(
                self.rcf.get('my.tracer.name'), self.rcf.get('my.zoom'), self.rcf.get('my.project'),
                self.start_time.strftime('%Y%m%d'), self.subdir_tag, run_mode, iter_num)
        else:
            new_job_name = '%s-%s-%s-%s-%s-%i'%(
                self.rcf.get('my.tracer.name'), self.rcf.get('my.zoom'), self.rcf.get('my.project'),
                self.start_time.strftime('%Y%m%d'), run_mode, iter_num)
        self.rcf.replace_add('queue.%s.option.J.%s'%(qcmd, run_step), new_job_name)

        job_lines = ['#!/bin/bash --login\n\n']

        # Get a list of all options. For each option, check whether this option is defined specifically for this
        # run step. If not, then fill the option in from the generic list.
        # First a list of all options, currently 'J N p t A o e'
        all_options = self.rcf.get('queue.%s.options.default'%qcmd).split()
        # Now a list of options for this specific run step
        run_step_options = self.rcf.get('queue.%s.options.%s'%(qcmd, run_step), default='').split()
        for step_option in run_step_options:
            if step_option.startswith('-'):
                remove_option = step_option.strip('-')
                all_options.remove(remove_option)
            else:
                if not step_option in all_options:
                    all_options.append(step_option)

        # The argument kwargs may contain a sequence of key=value pairs to override the SLURM arguments specified
        # in the rc file. For example, say the rc file contains the specification 'queue.sbatch.option.A : co2'. Normally,
        # this would result in a '#SBATCH -A co2' line in the job file. However, if we pass 'A=ch4' in kwargs, then the
        # job file will have '#SBATCH -A ch4' instead.
        for option in all_options:
            opt_key = 'queue.%s.option.%s.%s'%(qcmd, option, run_step)
            if opt_key not in self.rcf:
                opt_key = 'queue.%s.option.%s'%(qcmd, option)
            opt_string = self.rcf.get(opt_key, default='')

            if option in kwargs:
                opt_string = kwargs[option]

            # The rc file contains a list of all possible options that may be specified, but not all options are necessary.
            # E.g., if priority is not specified, the system will automatically assign a priority. In that case,
            # opt_string will be a null string, and there is no need to add that to the sbatch options.
            if len(opt_string) > 0:
                # need to distinguish between a long option and a short option
                if len(option) == 1:
                    job_lines.append('%s -%s %s\n'%(job_mod, option, opt_string))
                else:
                    job_lines.append('%s --%s=%s\n'%(job_mod, option, opt_string))

        job_lines.append('\n')

        # Insert any additional text necessary
        machine_name = self.rcf.get('my.machine')
        header_key = 'queue.%s.%s.job.header.file'%(qcmd, machine_name)
        if header_key in self.rcf:
            file_name = self.rcf.get(header_key)
            job_lines.append('# header inserted from %s\n'%file_name)
            with open(file_name, 'r') as hfid:
                for line in hfid.readlines():
                    job_lines.append(line)
            job_lines.append('\n')

        # On Discover, SLURM does not have a flag to export environment variables, so we need to manually set OMP_NUM_THREADS
        if omp_threads is None: # has not been set by kwargs
            if run_step in ['done']:
                omp_threads = self.rcf.get('par.maxthreads', 'int')
            elif run_step in ['dep']:
                omp_threads = self.rcf.get('par.departure.threads', 'int', default=1) # use multiprocessing to process satellite data in parallel
            else:
                omp_threads = self.rcf.get('par.nthread', 'int')
        omp_thread_line = 'export OMP_NUM_THREADS=%i'%omp_threads
        job_lines.append('%s\n'%omp_thread_line)

        job_lines.append('%s\n'%cmd_line)

        # Any footer/epilogue lines?
        footer_key = 'queue.%s.%s.job.footer.file'%(qcmd, machine_name)
        if footer_key in self.rcf:
            job_lines.append('\n')
            file_name = self.rcf.get(footer_key)
            job_lines.append('# footer inserted from %s\n'%file_name)
            with open(file_name, 'r') as hfid:
                for line in hfid.readlines():
                    job_lines.append(line)

        return job_lines

    def submitJob(self, job_command, t_sleep=60, num_tries=10):

        job_submitted = False
        i_try = 0
        while (not job_submitted) and (i_try <= num_tries):
            p = subprocess.Popen(job_command, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            out_string, err_string = p.communicate()
            i_try = i_try + 1
            if p.returncode == self.SLURM_OK:
                job_submitted = True
            else:
                logging.error('sbatch failed with error :: %s'%err_string.strip())
                time.sleep(t_sleep)

        if job_submitted:
            job_id = out_string.strip().split()[-1] # out_string will be something like 'Submitted batch job 1818625'
            logging.debug('Job ID : %s'%job_id)
            self.submitted_jobid = job_id

        return job_submitted

# Define aliases to import from other scripts
JobUtils = SLURM_Utils
JobSub = Sbatch
