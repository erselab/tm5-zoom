#!/usr/bin/env python
# -*- coding: utf-8 -*-

import logging
logging.basicConfig(format='[%(levelname)s] %(message)s', level=logging.INFO)

import sys, os, rc
from argparse import ArgumentParser, HelpFormatter
from datetime import datetime

sys.dont_write_bytecode = True

from Utilities import checkDir, ANSI_Colors
from netCDF4 import Dataset

# Define some return codes here
retcode_FAIL = -1
retcode_LOOP = 1
retcode_ERROR = 253
retcode_SUCCESS = 0

# Class for colored text
ansi = ANSI_Colors()

parser = ArgumentParser(
    usage='Usage: %(prog)s <options> action rc-file',
    formatter_class=lambda prog: HelpFormatter(prog,max_help_position=30,width=130),
    )

# There can be four positional arguments for the first position, 'initiate', 'setup', 'forward', 'adjoint', 'departure' and 'finish'.
# The  argument 'forward', can take an additional optional argument, '--new', that determines whether it's the first forward run or
# part of a gradient test iteration. There is a compulsory positional argument at the end, for the rc file. There are also
# compulsory 'optional' arguments '-s' and '-e'. Finally, there is a truly optional argument '--tag' which specifies the folder
# label for a particular run. There are also optional arguments to change computing resource requests.

g1 = parser.add_argument_group('Calendar', 'Specify time span of model run (mandatory)')
g1.add_argument(
    '--start', '-s', dest='start_time', nargs=3, type=int,
    required=True, metavar=('Y','M','D'), help='Beginning of simulation time, in form Y(ear) M(month) D(day)',
    )
g1.add_argument(
    '--end',   '-e', dest='end_time',   nargs=3, type=int,
    required=True, metavar=('Y','M','D'), help='End of simulation time, in form Y(ear) M(month) D(day)',
    )

g2 = parser.add_argument_group('Queue', 'Options to modify SLURM parameters')
g2.add_argument(
    '--walltime', dest='wall_time', type=int, metavar='Minutes',
    help='Optional specification of the wall clock limit on the run steps of the job',
    )
g2.add_argument(
    '--setuptime', dest='setup_time', type=int, metavar='Minutes',
    help='Optional specification of the wall clock limit on the setup job',
    )
g2.add_argument(
    '--deptime', dest='dep_time', type=int, metavar='Minutes',
    help='Optional specification of the wall clock limit on the departure calculation step',
    )
g2.add_argument(
    '--account', '-A', dest='account', metavar='ACCT',
    help='Optional specification of account/project to run on, when a user has multiple projects',
    )
g2.add_argument('--partition', '-P', dest='partition', help='Optional specification of partition',)
g2.add_argument('--qos', '-Q', dest='qos', metavar='QoS', help='Optional specification of quality of service')

g4 = parser.add_argument_group('Setup', 'Setup options')
g4.add_argument(
    '--tag', '-t', dest='dir_tag', default='', metavar='Label',
    help='Optional folder tag to separate multiple runs with same start/end times',
    )
g4.add_argument(
    '--init-cond', dest='init_condition', default='ones', metavar='Init vector',
    help='The initial state vector around which to evaluate the gradient. Can be ones, zeros or random.',
    )

g3 = parser.add_argument_group('Internal', 'Options used by %(prog)s to pass information between steps ' + ansi.fail('(not to be provided by user)'))
g3.add_argument('--iter', dest='iter', type=int, default=0, help='Iteration number')
g3.add_argument('--okfile', dest='ok_file', default='', help='File which signals a successful run')
g3.add_argument('--jobid', dest='jobid', default='', metavar='ID', help='The PBS ID of the current job')
g3.add_argument(
    '--new', '-n', dest='new', action='store_true', default=False,
    help='Specify that a forward/adjoint run is in the first iteration of a set of iterations',
    )

# With argparse, positional arguments have to be specified as well
parser.add_argument(
    'action', choices=['initiate', 'setup', 'forward', 'adjoint', 'departure', 'finish'], metavar='action',
    help='What should I do with the model? Specify the step of gradient test, one of %s, %s, %s, %s, %s or %s. \
        Note that only %s should be supplied by the user.'%(
        ansi.ok('setup'), ansi.ok('initiate'), ansi.ok('forward'), ansi.ok('departure'), ansi.ok('adjoint'), ansi.ok('finish'),
        ansi.ok('initiate')),
    )
parser.add_argument('rc_file', metavar='rc-file', help='Name of the rc file to run the model')

args = parser.parse_args()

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
from queue_utils_orion import JobSub

# Create a JobSub instance
qmgr = JobSub(rc_file, start_time, end_time, args.dir_tag)

# The basic command, 'gradtest-orion.py -s start -e end --jobid ID', is common to all stages
command = '%s --start %s --end %s --jobid $SLURM_JOB_ID'%(prog_name, start_time_string, end_time_string)

# Carry forward SLURM options
if args.wall_time is not None:
    command = command + ' --walltime %i'%(args.wall_time)
if args.setup_time is not None:
    command = command + ' --setuptime %i'%(args.setup_time)
if args.dep_time is not None:
    command = command + ' --deptime %i'%(args.dep_time)
if args.account is not None:
    command = command + ' --account %s'%(args.account)
if args.partition is not None:
    command = command + ' --partition %s'%(args.partition)
if args.qos is not None:
    command = command + ' --qos %s'%(args.qos)
if len(args.dir_tag) > 0:
    command = command + ' --tag %s'%(args.dir_tag)

# Keep track of currently running jobs in a centralized file
db_file = os.path.join(rcf.get('my.log.dir'), 'running_jobs.sql')
jobs = RunningJobs(db_file)

# If we're initiating a gradient test from one of the front end nodes no need to do much. Just write a job script,
# submit it, and exit. We want '--new forward'.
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

    next_step = 'setup'
    next_iter = args.iter # 0 to begin with
    ok_file = qmgr.rcf.get('PyShell.em.filename')
    # The command line should be
    # prog_name -s starting_date -e ending_date setup rc_file
    command = command + ' --iter %i --okfile %s setup %s'%(next_iter, ok_file, rc_file)

    next_job = True

# For all other actions, we need to add to the python path and create a RunTM5 object
if args.action in ['setup', 'forward', 'adjoint', 'departure', 'finish']:
    job_start = datetime.now()

    base_py_dir = os.path.join(rcf.get('my.home'), rcf.get('my.tm5.base'), 'py', 'main')
    util_py_dir = os.path.join(rcf.get('my.home'), rcf.get('my.tm5.base'), 'py', 'helper')
    f2py_py_dir = os.path.join(rcf.get('my.home'), rcf.get('my.tm5.base'), 'f2py', 'lib')
    proj_py_dir = os.path.join(rcf.get('my.home'), rcf.get('my.proj.root'), 'tracer', rcf.get('my.tracer.name'), 'py')

    sys.path.append(base_py_dir)
    sys.path.append(util_py_dir)
    sys.path.append(f2py_py_dir)
    sys.path.append(proj_py_dir)

    from ToolChains import GradientTest

    resume = args.action != 'setup'
    g = GradientTest(start_time_tuple, end_time_tuple, args.dir_tag, resume=resume)
    if resume:
        g.load_convergence()

if args.action == 'setup':
    g.GradTest_init(init_condition=args.init_condition)

    # check for the OK file
    if not os.path.isfile(args.ok_file):
        msg = "OK file %s not found"%args.ok_file
        logging.error(msg)
        logging.error("Iter %i %s run did not complete successfully"%(args.iter, args.action))
        raise RuntimeError(msg)

    # save the state, no convergence state yet
    g.save()

    # After setup, the next step should be
    # gradtest-theia.py -s start -e end --iter 0 --new forward rc_file
    next_step = 'fwd'
    next_iter = args.iter
    ok_file = os.path.join(qmgr.rcf.get('output.dir'), 'tm5.ok')
    command = command + ' --iter %i --okfile %s --new forward %s'%(next_iter, ok_file, rc_file)
    next_job = True

if args.action == 'forward':
    if not args.new: # fwd run is part of g.GradTest_step()
        g.tm5.state_preco = g.x0 - g.alpha*g.tm5.adjoint_state_preco

    g.ModifyPriorState('write')
    g.tm5.RunForward()

    # check for the OK file
    if not os.path.isfile(args.ok_file):
        msg = "OK file %s not found"%args.ok_file
        logging.error(msg)
        logging.error("Iter %i %s run did not complete successfully"%(args.iter, args.action))
        raise RuntimeError(msg)

    # save the state
    g.save()
    g.save_convergence()

    next_step = 'dep'
    next_iter = args.iter
    ok_file = os.path.join(qmgr.rcf.get('output.dir'), 'tm5.ok')
    if args.new:
        command = command + ' --iter %i --okfile %s --new departure %s'%(next_iter, ok_file, rc_file) # no need to calculate convergence, hence the --new
    else:
        command = command + ' --iter %i --okfile %s departure %s'%(next_iter, ok_file, rc_file)
    next_job = True

if args.action == 'departure':
    g.GradTest_dep()
    if not args.new:
        g.calculate_convergence()

    if g.finished:
        if g.converged:
            logging.info('Gradient test finished successfully')
        else:
            logging.error('Gradient test ended in vain')
        next_job = False

    else:
        # save the state
        g.save()
        g.save_convergence()

        # determine the next step
        if args.new:
            next_step = 'adj'
            next_iter = args.iter
            ok_file = os.path.join(qmgr.rcf.get('output.dir'), 'tm5.ok')
            command = command + ' --iter %i --okfile %s adjoint %s'%(next_iter, ok_file, rc_file)

        else:
            next_step = 'fwd'
            next_iter = args.iter + 1
            ok_file = os.path.join(qmgr.rcf.get('output.dir'), 'tm5.ok')
            command = command + ' --iter %i --okfile %s forward %s'%(next_iter, ok_file, rc_file)

        next_job = True

if args.action == 'adjoint':
    g.GradTest_adj()
    g.GradTest_init_after_adj()

    # save the state
    g.save()
    g.save_convergence()

    next_step = 'fwd'
    next_iter = args.iter + 1
    ok_file = os.path.join(qmgr.rcf.get('output.dir'), 'tm5.ok')
    command = command + ' --iter %i --okfile %s forward %s'%(next_iter, ok_file, rc_file)
    next_job = True

# Print info about run time and queue time, upon successful completion
if args.action in ['setup', 'forward', 'adjoint', 'departure'] and len(args.jobid) > 0:
    try:
        job_end = datetime.now()
        queue_time = qmgr.formatTimeDelta(qmgr.getQueueTime(args.jobid))
        job_num = args.jobid.split('.')[0]
        run_time = qmgr.formatTimeDelta(job_end-job_start)
        logging.info('Job %s queued for %s, completed in %s'%(job_num, queue_time, run_time))
    except:
        logging.info('Error getting job info upon completion, proceeding with next job')

if next_job:

    job_file = qmgr.job_file(next_step, next_iter)
    checkDir(job_file)

    # Modify SLURM options, if needed
    job_res_dict = {}
    if args.wall_time is not None and next_step in ['fwd', 'adj']:
        job_res_dict['t'] = '%s'%args.wall_time
    if args.setup_time is not None and next_step == 'setup':
        job_res_dict['t'] = '%s'%args.setup_time
    if args.dep_time is not None and next_step == 'dep':
        job_res_dict['t'] = '%s'%args.dep_time
    if args.account is not None:
        job_res_dict['A'] = args.account
    if args.partition is not None:
        job_res_dict['partition'] = args.partition
    if args.qos is not None:
        job_res_dict['qos'] = args.qos

    slurm_lines = qmgr.makeJobScript(next_step, command, iter_num=next_iter, **job_res_dict)
    with open(job_file, 'w') as fid:
        fid.writelines(slurm_lines)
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

        check_job_id = 'None' # hack, until we get rid of the checker job
        if not jobs.replace_add_job(os.path.basename(prog_name), args, rc_file, main_job_id, check_job_id, next_step, next_iter):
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
