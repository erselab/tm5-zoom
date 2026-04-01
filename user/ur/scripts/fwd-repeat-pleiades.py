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

parser = ArgumentParser(usage='Usage: %(prog)s <options> action rc-file',
    formatter_class=lambda prog: HelpFormatter(prog,max_help_position=30,width=120))

parser.add_argument('--start', '-s', dest='start_time', nargs=3, type=int, required=True, metavar=('Y','M','D'),
    help='Beginning of simulation time, in form Y(ear) M(month) D(day)')
parser.add_argument('--end',   '-e', dest='end_time',   nargs=3, type=int, required=True, metavar=('Y','M','D'),
    help='End of simulation time, in form Y(ear) M(month) D(day)')
parser.add_argument('--tag', '-t', dest='dir_tag', default='', metavar='Label',
    help='Optional folder tag to separate multiple runs with same start/end times')

# Arguments to change the resource list
parser.add_argument('--walltime', dest='wall_time', type=int, metavar='Seconds',
    help='Optional specification of the wall clock limit on the job')
parser.add_argument('--threads', dest='threads', type=int, metavar='Threads',
    help='Optional specification of the number of threads')
parser.add_argument('--cpu-model', dest='cpu_model', metavar='CPU model',
    help='Optional specification of the CPU model, choose from ivy (Ivy Bridge), san (Sandy Bridge), has (Haswell) and bro (Broadwell)')
parser.add_argument('--account', '-A', dest='account', metavar='ACCT',
    help='Optional specification of account/project to run on, when a user has multiple projects')
parser.add_argument('--os', dest='os', metavar='OS',
    help='Specify the OS to run on, one of [sles12, sles15, toss3]. In the future, toss3 will be the default.')

parser.add_argument('--iter', dest='iter', type=int, default=0, metavar='I',
    help='Iteration in a job chain %s'%ansi.fail('(internal use)'))
parser.add_argument('--maxiter', dest='maxiter', type=int, default=10, metavar='max_I',
    help='Maximum number of iterations')
parser.add_argument('--okfile', dest='ok_file', default='', metavar='File',
    help='File which signals a successful run %s'%ansi.fail('(internal use)'))
parser.add_argument('--jobid', dest='jobid', default='', metavar='ID',
    help='The PBS ID of the current job %s'%ansi.fail('(internal use)'))

# Should we skip assembling emissions?
parser.add_argument('--no-emis', dest='emis', action='store_false', default=True,
    help='Do not call SetupEmission before running forward')

# Sub-parser for the init step
init_parser = parser.add_mutually_exclusive_group()
init_parser.add_argument('--fwd', dest='fwd', action='store_true', default=False, \
    help='Initiate a forward run chain')
init_parser.add_argument('--adj', dest='adj', action='store_true', default=False, \
    help='Initiate an adjoint run chain')
# Should we create emissions before running?

parser.add_argument('action', choices=['initiate', 'setup', 'forward', 'adjoint'], metavar='action', \
    help='What should I do with the model? Initiate a sequence of forward or adjoint runs with %s or %s respectively.'%\
    (ansi.ok('initiate --fwd'), ansi.ok('initiate --adj')))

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
from queue_utils_pleiades import JobSub

# Create a JobSub instance
qmgr = JobSub(rc_file, start_time, end_time, args.dir_tag)

# The basic command, '-s start -e end --jobid ID', is common to all stages
command = '%s --start %s --end %s --jobid $PBS_JOBID --maxiter %i'%(prog_name, start_time_string, end_time_string, args.maxiter)

if len(args.dir_tag) > 0:
    command = command + ' --tag %s'%(args.dir_tag)

# Keep track of currently running jobs in a centralized file
db_file = os.path.join(rcf.get('my.log.dir'), 'running_jobs.sql')
jobs = RunningJobs(db_file)

# If we're initiating a job chain from one of the front end nodes no need to do much. Just write a job script,
# submit it, and exit. We want 'setup'.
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

    if args.fwd:

        if args.emis:
            next_step = 'setup'
            next_iter = args.iter # 0 to begin with
            ok_file = qmgr.rcf.get('PyShell.em.filename')
            # The command line should be
            # prog_name -s starting_date -e ending_date setup rc_file
            command = command + ' --iter %i --okfile %s setup %s'%(next_iter, ok_file, rc_file)

        else:
            next_step = 'fwd'
            next_iter = args.iter
            ok_file = os.path.join(qmgr.rcf.get('output.dir'), 'tm5.ok')
            command = command + ' --iter %i --okfile %s forward %s'%(next_iter, ok_file, rc_file)

    elif args.adj:
        next_step = 'adj'
        next_iter = args.iter
        ok_file = os.path.join(qmgr.rcf.get('output.dir'), 'tm5.ok')
        command = command + ' --iter %i --okfile %s adjoint %s'%(next_iter, ok_file, rc_file)

    next_job = True

# For all other actions, we need to add to the python path and create a RunTM5 object
if args.action in ['setup', 'forward', 'adjoint']:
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

    r.SetupEmissions()

    # check for the OK file
    if not os.path.isfile(args.ok_file):
        msg = "OK file %s not found"%args.ok_file
        logging.error(msg)
        logging.error("Iter %i %s run did not complete successfully"%(args.iter, args.action))
        raise RuntimeError(msg)

    # After setup, the next step should be a forward run
    next_step = 'fwd'
    next_iter = args.iter
    ok_file = os.path.join(qmgr.rcf.get('output.dir'), 'tm5.ok')
    command = command + ' --iter %i --okfile %s forward %s'%(next_iter, ok_file, rc_file)
    next_job = True

if args.action == 'forward':

    r.RunForward()

    # check for the OK file
    if not os.path.isfile(args.ok_file):
        msg = "OK file %s not found"%args.ok_file
        logging.error(msg)
        logging.error("Iter %i %s run did not complete successfully"%(args.iter, args.action))
        raise RuntimeError(msg)

    # The next job should run another forward run
    next_step = 'fwd'
    next_iter = args.iter+1
    ok_file = os.path.join(qmgr.rcf.get('output.dir'), 'tm5.ok')
    command = command + ' --iter %i --okfile %s forward %s'%(next_iter, ok_file, rc_file)
    next_job = True

if args.action == 'adjoint':

    r.RunBackward()

    # check for the OK file
    if not os.path.isfile(args.ok_file):
        msg = "OK file %s not found"%args.ok_file
        logging.error(msg)
        logging.error("Iter %i %s run did not complete successfully"%(args.iter, args.action))
        raise RuntimeError(msg)

    next_step = 'adj'
    next_iter = args.iter+1
    ok_file   = os.path.join(qmgr.rcf.get('output.dir'), 'tm5.ok')
    command   = command + ' --iter %i --okfile %s forward %s'%(next_iter, ok_file, rc_file)
    next_job = True

# Print info about run time and queue time, upon successful completion
if args.action in ['setup', 'forward', 'adjoint'] and len(args.jobid) > 0:
    job_end = datetime.now()
    job_dict = qmgr.getJobSpecs(args.jobid)
    queue_time = qmgr.formatTimeDelta(qmgr.getQueueTime(job_dict))
    job_num = args.jobid.split('.')[0]
    run_time = qmgr.formatTimeDelta(job_end-job_start)
    logging.info('Job %s queued for %s, completed in %s (%i seconds)'%\
        (job_num, queue_time, run_time, (job_end-job_start).total_seconds()))

if next_iter >= args.maxiter:
    next_job = False
    logging.info('Job chain finished successfully')
    jobs.delete_job(os.path.basename(prog_name), args, rc_file)

if next_job:

    # Modify PBS options, if needed
    resource_list = {}
    if args.wall_time is not None:
        resource_list['walltime'] = args.wall_time
        command = command + ' --walltime %i'%(args.wall_time)
    if args.threads is not None:
        resource_list['ncpus'] = args.threads
        resource_list['ompthreads'] = args.threads
        command = command + ' --threads %i'%(args.threads)
    if args.cpu_model is not None:
        resource_list['model'] = args.cpu_model
        command = command + ' --cpu-model %s'%(args.cpu_model)
    if args.account is not None:
        resource_list['account'] = args.account
        command = command + ' --account %s'%(args.account)
    if args.os is not None:
        resource_list['aoe'] = args.os
        command = command + ' --os %s'%(args.os)
    modify_res_list = (len(resource_list.keys()) > 0)

    job_res_dict = {}
    # Are we specifying a custom account?
    if 'account' in resource_list:
        job_res_dict['W'] = qmgr.modifyResList(next_step, 'W', group_list=resource_list['account'])
        #job_res_dict['A'] = resource_list['account']
        resource_list.pop('account')
    # Do not modify the resource list if the next step is 'setup'
    if modify_res_list and not next_step == 'setup':
        job_res_dict['l'] = qmgr.modifyResList(next_step, 'l', **resource_list)
        if 'walltime' in resource_list and resource_list['walltime'] > 8*3600:
            job_res_dict['q'] = 'long'

    job_file = qmgr.job_file(next_step, next_iter)
    checkDir(job_file)

    qsub_lines = qmgr.makeJobScript(next_step, command, iter_num=next_iter, **job_res_dict)
    with open(job_file, 'w') as fid:
        fid.writelines(qsub_lines)
    if os.path.exists(ok_file):
        os.remove(ok_file)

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
