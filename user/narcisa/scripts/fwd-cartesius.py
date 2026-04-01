#!/usr/bin/env python
# -*- coding: utf-8 -*-

import logging
logging.basicConfig(format='[%(levelname)s] %(message)s', level=logging.INFO)

import sys, os
from argparse import ArgumentParser, HelpFormatter
from datetime import datetime

sys.dont_write_bytecode = True

# exit codes:
retcode_FAIL = -1
retcode_ERROR = 253

parser = OptionParser(usage='%prog [options] rc_file')
parser.add_option('-s', '--start', dest='startTime', help='Beginning of simulation time, in form Y,M,D,H', metavar='Y,M,D[,H]')
parser.add_option('-e', '--end', dest='endTime', help='End of simulation time, in form Y,M,D,H', metavar='Y,M,D[,H]')
parser.add_option('--tag', dest='dir_tag', default='', \
    help='Additional folder to create inside date-specific output folder', metavar='subdir_name')

# Should we generate emission?
parser.add_option('--emis', dest='emission', action="store_true", default=False, \
    help='Assemble emissions before running forward')

# Should we compile the model?
parser.add_option('--compile', dest='compile', action="store_true", default=False, \
    help='Compile the F90 code before running forward')
# new build ?
parser.add_option( '-n', '--new-build', dest='new_build', action="store_true", default=False, \
    help='Remove existing build before compilation.')
# number of build jobs:
parser.add_option( '-j', '--build-jobs', dest='build_jobs', action="store", default='', \
    help='Number of parallel build jobs that could be started.')

# Options to break forward run into several steps
fwd_group = OptionGroup(parser, 'Options for splitting a run')
fwd_group.add_option('--split', dest='split_spec', help='Split the total period into smaller chunks. P should be one of \
D (days), W (weeks), M (months) or Y (years). N is the number of days/weeks/months/years the \
largest chunk should be. If N is ommitted, it is assumed to be 1. If --step is ommitted, \
returns the number of chunks to stdout.', metavar='P[,N]')
fwd_group.add_option('--step', dest='step', type=int, help='Which step number to run?')
parser.add_option_group(fwd_group)

# parse arguments:
(options, args) = parser.parse_args()

# check arguments:
if len(args) != 1:
    sys.stderr.write('You must write one and exactly one rc file as argument\n')
    sys.exit(retcode_ERROR)
#endif
# extract rcfile name from first argument:
os.environ['pyshell.rc'] = os.path.realpath(args[0])


#
# * python paths
#

# base locations:
base_prefix = os.path.abspath( os.path.join( os.pardir, os.pardir, 'base' ) )
proj_prefix = os.path.abspath( os.path.join( os.pardir, os.pardir, 'proj' ) )
# location of f2py modules, might need to be build using '--f2py' flag:
f2py_prefix = os.path.join( base_prefix, 'f2py' )

# prepend the proper python paths
sys.path.insert( 0, os.path.join( base_prefix, 'py', 'main'   ) )
sys.path.insert( 0, os.path.join( base_prefix, 'py', 'helper' ) )
sys.path.insert( 0, os.path.join( f2py_prefix, 'lib'          ) )

# tools:
import rc

# If we're initiating a run, we need to

prog_name = os.path.realpath(sys.argv[0])
rc_file = os.path.realpath(args.rc_file)
rcf = rc.RcFile(rc_file)
start_time = datetime(*args.start_time)
end_time = datetime(*args.end_time)

start_time_string = ' '.join(['%i'%x for x in args.start_time])
end_time_string = ' '.join(['%i'%x for x in args.end_time])
start_time_tuple = tuple(args.start_time)
end_time_tuple = tuple(args.end_time)
os.environ['pyshell.rc'] = rc_file

scripts_dir = os.path.join(rcf.get('my.home'), 'scripts')
sys.path.append(scripts_dir)

from queue_libs import Sbatch, RunningJobs

# Create a Sbatch instance
batch = Sbatch(rc_file, start_time, end_time, args.dir_tag)

# The basic command, ' -s start -e end --jobid ID', is common to all stages
command = '%s --start %s --end %s --jobid $SLURM_JOBID'%(prog_name, start_time_string, end_time_string)

if len(args.dir_tag) > 0:
    command = command + ' --tag %s'%(args.dir_tag)

if args.split_spec:
    command = command + ' --split %s'%args.split_spec

# Keep track of currently running jobs in a centralized file
db_file = os.path.join(rcf.get('my.home'), 'running_jobs.sql')
jobs = RunningJobs(db_file)

if args.action == 'initiate':
    # Check if this is already running
    exist, job_ids = jobs.check_running(os.path.basename(prog_name), args, rc_file)
    if exist:
        job_list = []
        for id in job_ids:
            job_list.append(id[0])
            job_list.append(id[1])
        sys.stderr.write("This job is already running with IDs %s\n"%', '.join(job_list))
        raise RuntimeError

    if args.emis:
        if args.compile:
            command = command + ' --compile'

        next_step = 'setup'
        next_iter = args.iter # 0 to begin with
        ok_file = batch.rcf.get('PyShell.em.filename')
        # The command line should be
        # prog_name -s starting_date -e ending_date setup rc_file
        command = command + ' --iter %i --okfile %s setup %s'%(next_iter, ok_file, rc_file)

    else:
        next_step = 'fwd'
        next_iter = args.iter # should start from 0 anyway
        ok_file = os.path.join(batch.rcf.get('output.dir'), 'tm5.ok')
        command = command + ' --iter %i --okfile %s forward %s'%(next_iter, ok_file, rc_file)

    next_job = True

# For all other actions, we need to add to the python path and create a RunTM5 object
if args.action in ['setup', 'forward']:
    job_start = datetime.now()

    base_py_dir = os.path.join(rcf.get('my.home'), rcf.get('my.tm5.base'), 'py', 'main')
    util_py_dir = os.path.join(rcf.get('my.home'), rcf.get('my.tm5.base'), 'py', 'helper')
    f2py_py_dir = os.path.join(rcf.get('my.home'), rcf.get('my.tm5.base'), 'f2py', 'lib')
    proj_py_dir = os.path.join(rcf.get('my.home'), rcf.get('my.proj.root'), 'tracer', rcf.get('my.tracer.name'), 'py')

    sys.path.append(base_py_dir)
    sys.path.append(util_py_dir)
    sys.path.append(f2py_py_dir)
    sys.path.append(proj_py_dir)

    from RunTM5 import RunTM5

    r = RunTM5(start_time_tuple, end_time_tuple, args.dir_tag)

if args.action == 'setup':

    if args.compile:
        r.Compile()

    r.SetupEmissions()

    # check for the OK file
    if not os.path.isfile(args.ok_file):
        msg = "OK file %s not found"%args.ok_file
        logging.error(msg)
        logging.error("Iter %i %s run did not complete successfully"%(args.iter, args.action))
        raise RuntimeError(msg)

    # After setup, the next step should be a forward run
    next_step = 'fwd'
    next_iter = args.iter # first forward run should still have iter=0
    ok_file = os.path.join(batch.rcf.get('output.dir'), 'tm5.ok')
    command = command + ' --iter %i --okfile %s forward %s'%(next_iter, ok_file, rc_file)
    next_job = True

if args.action == 'forward':

    # Figure out if we need to split or not

    if args.split_spec:
        split_spec = args.split_spec.split(',')
        split_type = split_spec[0]
        if len(split_spec) > 1:
            split_period = int(split_spec[1])
        else:
            split_period = 1
        r.splitRunTime(split_type, split_period)
        n_split = r.split_run_periods['n_time']
        is_split = True
    else:
        n_split = 1
        is_split = False

    if not is_split:
        # old-fashined, single forward run
        r.RunForward()
        # the job chain ends here
        next_job = False

    else:
        r.RunForward_step(args.iter)

        # check for the OK file
        if not os.path.isfile(args.ok_file):
            msg = "OK file %s not found"%args.ok_file
            logging.error(msg)
            logging.error("Iter %i %s run did not complete successfully"%(args.iter, args.action))
            raise RuntimeError(msg)

        # the next job should be the next step, unless args.iter = n_split - 1
        if args.iter == n_split-1:
            next_job = False
        else:
            next_step = 'fwd'
            next_iter = args.iter + 1
            ok_file = os.path.join(batch.rcf.get('output.dir'), 'tm5.ok')
            command = command + ' --iter %i --okfile %s forward %s'%(next_iter, ok_file, rc_file)
            next_job = True

# Print info about run time and queue time, upon successful completion
if args.action in ['setup', 'forward'] and len(args.jobid) > 0:
    job_end = datetime.now()
    queue_time = batch.formatTimeDelta(batch.getQueueTime(args.jobid))
    job_num = args.jobid.split('.')[0]
    run_time = batch.formatTimeDelta(job_end-job_start)
    logging.info('Job %s queued for %s, completed in %s'%(job_num, queue_time, run_time))

if not next_job:
    logging.info('Forward run finished successfully')
    jobs.delete_job(os.path.basename(prog_name), args, rc_file)

if next_job:

    # Modify SLURM options, if needed
    job_res_dict = {}
    if args.wall_time > 0:
        # Do not modify job_res_dict if the current step is 'initiate', because then the next step is 'setup'
        if not next_step == 'setup':
            job_res_dict['t'] = args.wall_time
        # Even if job_res_dict is not modified, the specified wall time needs to be carried forward
        command = command + ' --walltime %i'%(args.wall_time)

    qsub_file = batch.job_file(next_step, next_iter)
    #checkDir(qsub_file)

    qsub_lines = batch.makeJobScript(next_step, command, iter_num=next_iter, **job_res_dict)
    with open(qsub_file, 'w') as fid:
        fid.writelines(qsub_lines)
    if os.path.exists(ok_file):
        os.remove(ok_file)

    job_command = [batch.rcf.get('queue'), qsub_file]

    if batch.submitJob(job_command):
        main_job_id = batch.submitted_jobid
        logging.info("Iteration %3i : submitted %s run (Job ID = %s)"%(next_iter, next_step, main_job_id))

        if not jobs.replace_add_job(os.path.basename(prog_name), args, rc_file, main_job_id, 'N/A', next_step, next_iter):
            # Interrupt the job chain
            if not batch.deleteJob(main_job_id):
                logging.error('Could not delete job %s, please delete manually'%(main_job_id))
            else:
                logging.error('Interrupting job chain because jobs could not be added to the SQL database')
            raise RuntimeError('Could not replace/add job to the SQL database')

    else:
        # Job submission failed
        msg = "Iteration %3i : job file %s could not be submitted"%(next_iter, qsub_file)
        logging.error(msg)
        raise RuntimeError(msg)
