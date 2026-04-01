#!/usr/bin/env python
# -*- coding: utf-8 -*-

from argparse import ArgumentParser, HelpFormatter
import sys, subprocess, os, logging

sys.dont_write_bytecode = True

from queue_utils import PBS_Utils

retcode_SUCCESS = 0
retcode_FAILURE = 127

parser = ArgumentParser(usage='Usage: %(prog)s <options> job_id', \
    formatter_class=lambda prog: HelpFormatter(prog,max_help_position=30,width=90))

"""
This script takes in two inputs, the name of a job script and a job ID, which is the PBS job ID of the script.
It checks to see if the particular job timed out. If it did, it resubmits the script. If, however, the job did
not time out, it raises an error. In case the original script is resubmitted, the checker script also needs to
be resubmitted, with a new job ID to check on.
"""

# The Job ID should be passed as a compulsory positional argument
parser.add_argument('job_id', help='The PBS job ID to check for timeout')

# The original script file which had that ID
parser.add_argument('--jobscript', dest='jobscript', required=True, metavar='script', \
    help='The original script which was submitted to yield the job ID')

# The checker script which needs to be resubmitted as well
parser.add_argument('--checker', dest='checker', required=True, metavar='script', \
    help='The checker script which must follow the resubmitted script')

args = parser.parse_args()

pbs = PBS_Utils()

# Derive the log file name from the location of the job script
dir_name = os.sep.join(args.jobscript.split(os.sep)[:-2])
logfile_name = os.path.join(dir_name, 'tm5var4d.log')
pbs.setLogFile(logfile_name)

xml_tree = pbs.getXML(args.job_id)

if not pbs.checkJobTimeout(xml_tree):
    # The main script had timed out
    logging.info('Job %s timed out, resubmitting'%args.job_id)
    job_command = ['qsub', args.jobscript]
    p = subprocess.Popen(job_command, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    out_string, err_string = p.communicate()
    out_string = bytes.decode(out_string)
    err_string = bytes.decode(err_string)

    if p.returncode != pbs.QSTAT_OK:
        raise RuntimeError('Resubmission of %s failed with message \n %s'%(args.jobscript, err_string.strip()))
    job_id = out_string.strip().split('.')[0]
    logging.info('Resubmitted main script as job %s'%job_id)

    # Now submit the checker script dependent on this Job ID
    check_job_name = 'check-%s'%job_id
    job_command = ['qsub', '-W', 'depend=afternotok:%s'%job_id, '-N', check_job_name, args.checker]
    p = subprocess.Popen(job_command, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    out_string, err_string = p.communicate()
    out_string = bytes.decode(out_string)
    err_string = bytes.decode(err_string)

    if p.returncode != pbs.QSTAT_OK:
        # Delete main job as well, if checker job submission failed
        if pbs.deleteJob(job_id):
            logging.error('Deleted main job %s'%job_id)
        else:
            logging.error('Could not delete main job %s'%job_id)
        raise RuntimeError('Submission of checker script %s failed with message \n %s'%(args.checker, err_string.strip()))
    job_id = out_string.strip().split('.')[0]
    logging.info('Resubmitted checker script as job %s'%job_id)

    sys.exit(retcode_SUCCESS)

else:
    sys.stderr.write('Script %s with ID %s did not time out, something else went wrong. Investigate!\n'%(args.jobscript, args.job_id))
    sys.stderr.write('PBS exit status was %i, not %i\n'%(pbs.pbsExitStatus(xml_tree), pbs.QSTAT_TIMEOUT_STATUS))
    logging.error('Job %s, which I was supposed to check, did not time out. Interrupting VAR4D chain.'%args.job_id)
    raise RuntimeError
