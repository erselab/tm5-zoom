#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, rc
sys.dont_write_bytecode = True
if sys.version_info <= rc.MIN_PYTHON_VERSION:
    raise RuntimeError(rc.PYTHON_VERSION_ERROR)

import logging, os
logging.basicConfig(format='[%(levelname)s] %(message)s', level=logging.INFO)

from argparse import ArgumentParser, HelpFormatter
from datetime import datetime
from Utilities import checkDir, ANSI_Colors

# Define some return codes here
retcode_FAIL = -1
retcode_LOOP = 1
retcode_ERROR = 253
retcode_SUCCESS = 0

# Class for colored text
ansi = ANSI_Colors()

parser = ArgumentParser(usage='Usage: %(prog)s <options> action rc-file', \
    formatter_class=lambda prog: HelpFormatter(prog,max_help_position=30,width=120))

parser.add_argument('--start', '-s', dest='start_time', nargs=3, type=int, required=True, metavar=('Y','M','D'), help='Beginning of simulation time, in form Y(ear) M(month) D(day)')
parser.add_argument('--end',   '-e', dest='end_time',   nargs=3, type=int, required=True, metavar=('Y','M','D'), help='End of simulation time, in form Y(ear) M(month) D(day)')
parser.add_argument('--tag', '-t', dest='dir_tag', default='', metavar='Label', help='Optional folder tag to separate multiple runs with same start/end times')

parser.add_argument('--walltime', dest='wall_time', type=int, metavar='Minutes',  default=0, help='Optional specification of the wall clock limit on the run step(s)')
parser.add_argument('--setuptime', dest='setup_time', type=int, metavar='Minutes', default=0, help='Optional specification of the wall clock limit on the setup step')
parser.add_argument('--cpu-model', dest='cpu_model', metavar='CPU model', help='Optional specification of the CPU model, choose from sand (Sandy Bridge) or hasw (Haswell)')
parser.add_argument('--account', '-A', dest='account', metavar='ACCT', help='Optional specification of account/project to run on, when a user has multiple projects')
parser.add_argument('--priority', '-p', dest='priority', type=int, metavar='P', help='Optional specification of job priority (0 means do not run, typically a few thousand)')
parser.add_argument('--qos', dest='qos', metavar='QoS', help='Optional specification of quality of service, where allnccs is the default on discover')
parser.add_argument('--partition', dest='partition', help='Optional specification of the partition to run on, where compute is the default on discover')
parser.add_argument('--omp-threads', dest='omp_threads', type=int, help='Optional specification of the number of OpenMP threads to run with, which is otherwise read from the rc file')

# If we split the run into several runs, we need to know which step we're at
parser.add_argument('--iter', dest='iter', type=int, default=0, metavar='I', help='Iteration in a job chain %s'%ansi.fail('(internal use)'))

parser.add_argument('--okfile', dest='ok_file', default='', metavar='File', help='File which signals a successful run %s'%ansi.fail('(internal use)'))
parser.add_argument('--jobid', dest='jobid', default='', metavar='ID', help='The SLURM ID of the current job %s'%ansi.fail('(internal use)'))

# Should we create emissions before running?
parser.add_argument('--no-emis', dest='emis', action='store_false', default=True, help='Do not call SetupEmission before running forward')
# Should we compile the code?
parser.add_argument('--compile', dest='compile', action='store_true', default=False, help='Compile the model before proceeding')
# Should we assemble the obs?
parser.add_argument('--assemble-obs', dest='make_obs', metavar='Obs type', help='Assemble [point] observations, [sat] observations or [all] observations.')

# Do we want to modify any rc keys?
parser.add_argument('--rc-keys', dest='rc_keys', metavar='key1:value1,key2:value2,...', help='Modify or add rc keys to those defined in the rc files')

# Do we want to split a forward run?
parser.add_argument('--split', dest='split_spec', metavar='P[,N]',
    help='Split the total period into smaller chunks. P should be one of D (days), W (weeks), M (months) or Y (years). \
    N is the number of days/weeks/months/years the largest chunk should be. If N is ommitted, it is assumed to be 1.')

parser.add_argument('action', choices=['initiate', 'setup', 'forward'], metavar='action', help='What should I do with the model? Initiate a forward run with %s.'%(ansi.ok('initiate')))

parser.add_argument('rc_file', metavar='rc-file', help='Name of the rc file to run the model')

args = parser.parse_args()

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

scripts_dir = os.path.join(rcf.get('my.home'), 'base', 'scripts')
sys.path.append(scripts_dir)

from queue_libs import RunningJobs
from queue_utils_discover import JobSub

# Create a JobSub instance
qmgr = JobSub(rc_file, start_time, end_time, args.dir_tag)

# The basic command, ' -s start -e end --jobid ID', is common to all stages
command = '%s --start %s --end %s --jobid $SLURM_JOB_ID'%(prog_name, start_time_string, end_time_string)

if len(args.dir_tag) > 0:
    command = command + ' --tag %s'%(args.dir_tag)

if args.split_spec:
    command = command + ' --split %s'%args.split_spec

if args.rc_keys is not None:
    command = command + ' --rc-keys %s'%args.rc_keys

# Keep track of currently running jobs in a centralized file
db_file = os.path.join(rcf.get('my.log.dir'), 'running_jobs.sql')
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

    if args.emis or (args.make_obs is not None) or args.compile:
        if args.compile:
            command = command + ' --compile'

        if args.make_obs is not None:
            command = command + ' --assemble-obs %s'%args.make_obs

        if not args.emis:
            command = command + ' --no-emis'

        next_step = 'setup'
        next_iter = args.iter # 0 to begin with
        ok_file = qmgr.rcf.get('PyShell.em.filename')
        # The command line should be
        # prog_name -s starting_date -e ending_date setup rc_file
        command = command + ' --iter %i --okfile %s setup %s'%(next_iter, ok_file, rc_file)

    else:
        next_step = 'fwd'
        next_iter = args.iter # should start from 0 anyway
        ok_file = os.path.join(qmgr.rcf.get('output.dir'), 'tm5.ok')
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

    if args.rc_keys is not None:
        key_value_pairs = args.rc_keys.split(',')
        for kv_pair in key_value_pairs:
            kv_split = kv_pair.split(':')
            if len(kv_split) != 2:
                raise RuntimeError('rc keys must be specified as key:value, which %s is not'%kv_pair)
            r.rcf.replace_add(kv_split[0], kv_split[1])
            print('Set rc key %s to %s as specified on the command line'%(kv_split[0],kv_split[1]))

if args.action == 'setup':

    if args.compile:
        r.Compile()

    if args.make_obs is not None:
        if args.make_obs in ['point', 'all']:
            r.SetupPointObservations()
        if args.make_obs in ['sat', 'all']:
            r.SetupSatObservations()

    if args.emis:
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
    ok_file = os.path.join(qmgr.rcf.get('output.dir'), 'tm5.ok')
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
            ok_file = os.path.join(qmgr.rcf.get('output.dir'), 'tm5.ok')
            command = command + ' --iter %i --okfile %s forward %s'%(next_iter, ok_file, rc_file)
            next_job = True

# Print info about run time and queue time, upon successful completion
if args.action in ['setup', 'forward'] and len(args.jobid) > 0:
    job_end = datetime.now()
    queue_time = qmgr.formatTimeDelta(qmgr.getQueueTime(args.jobid))
    job_num = args.jobid.split('.')[0]
    run_time = qmgr.formatTimeDelta(job_end-job_start)
    logging.info('Job %s queued for %s, completed in %s'%(job_num, queue_time, run_time))

if not next_job:
    logging.info('Forward run finished successfully')
    jobs.delete_job(os.path.basename(prog_name), args, rc_file)
    qmgr.sendCompletionEmail(rc_file, start_time, end_time, args.dir_tag)

if next_job:

    # Modify SLURM options, if needed
    job_res_dict = {}
    if args.setup_time > 0:
        # Only modify resource dict if the next step is setup
        if next_step == 'setup':
            job_res_dict['t'] = '%s'%args.setup_time
        # Even if job_res_dict is not modified, the specified setup time needs to be carried forward (not really, but might as well, doesn't hurt anybody)
        command = command + ' --setuptime %i'%(args.setup_time)
    if args.wall_time > 0:
        # Do not modify job_res_dict if the current step is 'initiate', because then the next step is 'setup'
        if not next_step in ['setup', 'done']:
            job_res_dict['t'] = '%s'%args.wall_time
        # Even if job_res_dict is not modified, the specified wall time needs to be carried forward
        command = command + ' --walltime %i'%(args.wall_time)
    if args.cpu_model is not None:
        job_res_dict['C'] = args.cpu_model
        command = command + ' --cpu-model %s'%(args.cpu_model)
    if args.account is not None:
        job_res_dict['A'] = args.account
        command = command + ' --account %s'%(args.account)
    if args.priority is not None:
        job_res_dict['priority'] = '%s'%args.priority
        command = command + ' --priority %i'%(args.priority)
    if args.qos is not None:
        job_res_dict['qos'] = args.qos
        command = command + ' --qos %s'%args.qos
    if args.partition is not None:
        job_res_dict['partition'] = args.partition
        command = command + ' --partition %s'%args.partition
    if args.omp_threads is not None:
        job_res_dict['omp_threads'] = args.omp_threads
        job_res_dict['ntasks'] = '%s'%args.omp_threads
        command = command + ' --omp-threads %i'%args.omp_threads

    job_file = qmgr.job_file(next_step, next_iter)
    checkDir(job_file)

    qsub_lines = qmgr.makeJobScript(next_step, command, iter_num=next_iter, **job_res_dict)
    with open(job_file, 'w') as fid:
        fid.writelines(qsub_lines)
    if os.path.exists(ok_file):
        os.remove(ok_file)

    # make symlink called 'jobfile.latest'
    job_sym = os.path.join(os.path.dirname(job_file), 'jobfile.latest')
    if os.path.exists(job_sym):
        os.remove(job_sym)
    os.symlink(os.path.basename(job_file), job_sym)

    job_command = [qmgr.rcf.get('queue'), job_file]

    if qmgr.submitJob(job_command):
        main_job_id = qmgr.submitted_jobid
        logging.info("Iteration %3i : submitted %s run (Job ID = %s)"%(next_iter, next_step, main_job_id))

        if not jobs.replace_add_job(os.path.basename(prog_name), args, rc_file, main_job_id, 'N/A', next_step, next_iter):
            # Interrupt the job chain
            if not qmgr.deleteJob(main_job_id):
                logging.error('Could not delete job %s, please delete manually'%(main_job_id))
            else:
                logging.error('Interrupting job chain because jobs could not be added to the SQL database')
            raise RuntimeError('Could not replace/add job to the SQL database')

    else:
        # Job submission failed
        msg = "Iteration %3i : job file %s could not be submitted"%(next_iter, job_file)
        logging.error(msg)
        raise RuntimeError(msg)
