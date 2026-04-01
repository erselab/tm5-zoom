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
from inspect import currentframe, getframeinfo
from Utilities import checkDir, ANSI_Colors
from netCDF4 import Dataset

# Define some return codes here
retcode_FAIL = -1
retcode_LOOP = 1
retcode_ERROR = 253
retcode_SUCCESS = 0

# Class for colored text
ansi = ANSI_Colors()

def getLineNumber():
    """
    A function for printing the file name and line number. Primarily used for debugging where a certain crash is occurring.
    Usage: print getLineNumber()
    """
    cf = currentframe()
    filename = getframeinfo(cf).filename
    lineno = cf.f_back.f_lineno
    return 'Line %i of file %s'%(lineno, os.path.basename(filename))

parser = ArgumentParser(
    usage='Usage: %(prog)s <options> action rc-file',
    formatter_class=lambda prog: HelpFormatter(prog,max_help_position=30,width=100),
    )

# There can be four positional arguments for the first position, 'initiate', 'forward', 'adjoint' and 'finish'. Two of them,
# 'forward' and 'adjoint', can take an additional optional argument, '--new'. There is a compulsory positional argument at
# the end, for the rc file. There are also compulsory 'optional' arguments '-s' and '-e'. Finally, there is a truly
# optional argument '--tag' which specifies the folder label for a particular run. There will also be an optional argument
# to allow the user to override the wall clock time limit.

g1 = parser.add_argument_group('Calendar', 'Specify time span of model run (mandatory)')

g1.add_argument('--start', '-s', dest='start_time', nargs=3, type=int,
    required=True, metavar=('Y','M','D'), help='Beginning of simulation time, in form Y(ear) M(month) D(day)',
    )
g1.add_argument('--end',   '-e', dest='end_time',   nargs=3, type=int,
    required=True, metavar=('Y','M','D'), help='End of simulation time, in form Y(ear) M(month) D(day)',
    )

g2 = parser.add_argument_group('Queue', 'Options to modify PBS parameters')

g2.add_argument(
    '--walltime', dest='wall_time', type=int, metavar='Seconds',
    help='Optional specification of the wall clock limit on the run steps',
    )
g2.add_argument(
    '--long-walltime', dest='long_walltime', type=int, metavar='Seconds',
    help='Optional specification of the wall clock time for the first and last forward runs',
    )
g2.add_argument(
    '--setuptime', dest='setup_time', type=int, metavar='Seconds',
    help='Optional specification of the wall clock limit on the setup step',
    )
g2.add_argument(
    '--dep-time', dest='dep_time', type=int, metavar='Seconds',
    help='Optional specification of the wall clock limit on the departure calculation step',
    )
g2.add_argument(
    '--long-deptime', dest='long_dep_time', type=int, metavar='Seconds',
    help='Optional specification of the wall clock time for the first and last departures calculation, which can take longer because of additional sampling',
    )
g2.add_argument(
    '--done-time', dest='done_time', type=int, metavar='Seconds',
    help='Optional specification of the wall clock time for the done step, which can take a while for long term inversions',
    )
g2.add_argument(
    '--threads', dest='threads', type=int, metavar='Threads',
    help='Optional specification of the number of threads',
    )
g2.add_argument(
    '--cpu-model', dest='cpu_model', metavar='CPU',
    help='Optional specification of the CPU model, choose from ivy (Ivy Bridge), san (Sandy Bridge), has (Haswell) and bro (Broadwell)',
    )
g2.add_argument(
    '--os', dest='os', metavar='OS',
    help='Specify the OS to run on, one of [sles12, sles15, toss3]. In the future, toss3 will be the default.',
    )
g2.add_argument(
    '--account', '-A', dest='account', metavar='ACCT',
    help='Optional specification of account/project to run on, when a user has multiple projects',
    )
g2.add_argument(
    '--queue', '-q', dest='queue', metavar='Queue',
    help="Optional queue to run in, one of normal, long, low, debug and devel (default: normal)",
    )

g3 = parser.add_argument_group('Setup', 'Setup options')

# It is possible to continue an already converged run, to better convergence
g3.add_argument(
    '--continue', dest='optim_prior', action="store_true", default=False,
    help='Restart from an optimized emission state instead of prior emissions %s'%ansi.fail('(may not work)'),
    )
# When we initiate a job chain, it is possible to tell the script that we are restarting a previously interrupted job chain
g3.add_argument(
    '--restart', '-r', dest='restart', action='store_true', default=False,
    help='Use with initiate to restart a previously interrupted job chain %s'%ansi.fail('(may not work)'),
    )
g3.add_argument(
    '--tag', '-t', dest='dir_tag', default='', metavar='Label',
    help='Optional folder tag to separate multiple runs with same start/end times',
    )
g3.add_argument(
    '--assemble-obs', dest='make_obs', metavar='Obs type',
    help='Assemble [point] observations, [sat] observations or [all] observations.',
    )
g3.add_argument('--refresh-rc', dest='refresh_rc', action='store_true', default=False,
    help='Refresh the rc settings on each iteration')

g4 = parser.add_argument_group('Internal', 'Options used by %(prog)s to pass information between steps ' + ansi.fail('(not to be provided by user)'))

g4.add_argument(
    '--new', '-n', dest='new', action='store_true', default=False,
    help='Specify that a forward/adjoint run is in the first iteration of a 4DVAR chain',
    )
g4.add_argument(
    '--iter', dest='iter', type=int, default=0, metavar='I',
    help='Iteration in a 4DVAR chain',
    )
g4.add_argument(
    '--okfile', dest='ok_file', default='', metavar='File',
    help='File which signals a successful run',
    )
g4.add_argument(
    '--jobid', dest='jobid', default='', metavar='ID',
    help='The PBS ID of the current job',
    )

# With argparse, positional arguments have to be specified as well
parser.add_argument(
    'action', metavar='action',
    choices=['initiate', 'setup', 'forward', 'departure', 'adjoint', 'finish', 'restart'],
    help='What should I do with the model? Specify the step of 4DVAR, one of %s, %s, %s, %s or %s. To restart a previously \
    interrupted job chain, specify %s. Note that %s is for internal use. Use %s to restart a job chain from a front end.'%(
        ansi.ok('setup'), ansi.ok('initiate'), ansi.ok('forward'), ansi.ok('adjoint'), ansi.ok('finish'),
        ansi.warn('restart'), ansi.warn('restart'), ansi.warn('--restart initiate')
        ),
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
from queue_utils_pleiades import JobSub

# Create a JobSub instance
qmgr = JobSub(rc_file, start_time, end_time, args.dir_tag)

# We need to know whether the next job is the first or last calculation of departures. If so, we might
# want to give it more time, since it can take longer if more observations are sampled and station
# time series constructed. The flag for this is False by default, and set to True later as needed.
first_or_last_dep = False
# The first or last forward run can also take longer than usual because we will be sampling more obs
# and writing out more output, such as 3D mole fractions.
first_or_last_fwd = False

# The basic command, 'var4d-pleiades.py -s start -e end --jobid ID', is common to all stages
command = '%s --start %s --end %s --jobid $PBS_JOBID'%(prog_name, start_time_string, end_time_string)

# Modify PBS options, if needed
resource_list = {}

if args.wall_time is not None:
    resource_list['walltime'] = args.wall_time
    command = command + ' --walltime %i'%(args.wall_time)
if args.long_walltime is not None:
    resource_list['long_walltime'] = args.long_walltime
    command = command + ' --long-walltime %i'%(args.long_walltime)
if args.setup_time is not None:
    resource_list['setuptime'] = args.setup_time
    command = command + ' --setuptime %i'%(args.setup_time)
if args.dep_time is not None:
    resource_list['dep_time'] = args.dep_time
    command = command + ' --dep-time %i'%(args.dep_time)
if args.long_dep_time is not None:
    resource_list['long_dep_time'] = args.long_dep_time
    command = command + ' --long-deptime %i'%(args.long_dep_time)
if args.done_time is not None:
    resource_list['done_time'] = args.done_time
    command = command + ' --done-time %i'%(args.done_time)
if args.threads is not None:
    resource_list['ncpus'] = args.threads
    resource_list['ompthreads'] = args.threads
    command = command + ' --threads %i'%(args.threads)
if args.cpu_model is not None:
    resource_list['model'] = args.cpu_model
    command = command + ' --cpu-model %s'%(args.cpu_model)
if args.os is not None:
    resource_list['aoe'] = args.os
    command = command + ' --os %s'%(args.os)
if args.account is not None:
    resource_list['account'] = args.account
    command = command + ' --account %s'%(args.account)
if args.queue is not None:
    resource_list['queue'] = args.queue
    command = command + ' --queue %s'%(args.queue)

modify_res_list = ( len(resource_list.keys()) > 0 )

if len(args.dir_tag) > 0:
    command = command + ' --tag %s'%(args.dir_tag)
if args.refresh_rc:
    command = command + ' --refresh-rc'

# Keep track of currently running jobs in a centralized file
db_file = os.path.join(rcf.get('my.log.dir'), 'running_jobs.sql')
jobs = RunningJobs(db_file)

# If we're initiating a 4DVAR from one of the front end nodes no need to do much. Just write a job script,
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

    if args.restart:
        next_step = 'restart'
        # for a restart, next_iter = dimension of g_c
        state_file = os.path.join(qmgr.rcf.get('output.dir'), qmgr.rcf.get('optimize.communication.file'))
        if os.path.isfile(state_file):
            with Dataset(state_file, 'r') as fid:
                next_iter = len(fid.dimensions['dim_g'])
        else:
            next_iter = args.iter # 0 by default
        ok_file = os.path.join(qmgr.rcf.get('output.dir'), 'restart.ok')
        # The command line should be
        # prog_name -s starting_date -e ending_date restart rc_file
        command = command + ' --iter %i --okfile %s restart %s'%(next_iter, ok_file, rc_file)

    else:
        next_step = 'setup'
        next_iter = args.iter # 0 to begin with
        ok_file = qmgr.rcf.get('PyShell.em.filename')
        # The command line should be
        # prog_name -s starting_date -e ending_date setup rc_file
        command = command + ' --iter %i --okfile %s setup %s'%(next_iter, ok_file, rc_file)
        if args.make_obs is not None:
            command = command + ' --assemble-obs %s'%args.make_obs

    next_job = True

# For all other actions, we need to add to the python path and create a RunTM5 object
if args.action in ['setup', 'forward', 'departure', 'adjoint', 'finish', 'restart']:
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

    optim_module = rcf.get('my.optimizer.class')
    _temp = __import__('Optimizer', fromlist=[optim_module])
    try:
        Optimizer = _temp.__dict__[optim_module]
    except KeyError:
        message = "Class %s not defined in %s"%(optim_module,'Optimizer')
        logging.error(message)
        raise RuntimeError(message)
    except:
        message = "Unknown error importing %s"%optim_module
        logging.error(message)
        raise RuntimeError(message)

    r = RunTM5(start_time_tuple, end_time_tuple, args.dir_tag)

    def checkConvergenceMakeFwd(optim):
        # There are at least two places, at the end of an adjoint and at the end of a restart, where we need to check
        # for convergence and figure out what kind of forward run we need to submit. So put that code in this subroutine.
        # Since args, command, qmgr and rc_file are global objects that have been defined before this function is called
        # or defined, we can use those from inside. No need to pass them.
        ret_dict = {}

        finished = optim.converged or optim.finished
        # If we have finished but not converged, that's an error
        if finished and not optim.converged:
            message = '4DVAR did not converge successfully'
            logging.error(message)
            raise RuntimeError(message)

        if not finished:
            # If we haven't finished, submit a forward run
            # prog_name -s starting_date -e ending_date forward rc_file
            ret_dict['next_step'] = 'fwd'
            ret_dict['next_iter'] = args.iter+1
            ret_dict['ok_file'] = os.path.join(qmgr.rcf.get('output.dir'), 'tm5.ok')
            ret_dict['command'] = command + ' --iter %i --okfile %s forward %s'%(ret_dict['next_iter'], ret_dict['ok_file'], rc_file)

        else:
            # Submit a 'done' run
            # prog_name -s start -e end finish rc_file
            ret_dict['next_step'] = 'done'
            ret_dict['next_iter'] = args.iter+1
            # Do not check for tm5.ok, but check for optimized_state.nc4
            ret_dict['ok_file'] = qmgr.optim_state_file_name()
            ret_dict['command'] = command + ' --iter %i --okfile %s finish %s'%(ret_dict['next_iter'], ret_dict['ok_file'], rc_file)

        return ret_dict

if args.action == 'restart':
    try:
        opt = Optimizer(r, resume=True, refresh_rc=args.refresh_rc)
        opt.Restart = True
        opt.Var4Dsetup()
    except:
        logging.error('resume=True did not work, going through restart=True')
        opt = Optimizer(r)
        opt.SetupOptimizer(restart=True, optimized_prior_state=args.optim_prior)
        opt.load_convergence()

    # write/touch the OK file
    with open(args.ok_file, 'a'):
        os.utime(args.ok_file, None)

    # save the state
    opt.save()
    opt.save_convergence()

    # After a restart, the next step is always a forward run. Before that, though, we need to check for convergence.
    # This step is exactly like the one we would take at the end of an adjoint run.
    ret_dict = checkConvergenceMakeFwd(opt)
    next_step = ret_dict['next_step']
    next_iter = ret_dict['next_iter']
    ok_file   = ret_dict['ok_file']
    command   = ret_dict['command']
    next_job = True

if args.action == 'setup':

    if args.make_obs is not None:
        if args.make_obs in ['point', 'all']:
            r.SetupPointObservations()
        if args.make_obs in ['sat', 'all']:
            r.SetupSatObservations()

    opt = Optimizer(r)
    opt.SetupOptimizer(restart=False, optimized_prior_state=args.optim_prior)
    opt.converged = False
    opt.finished = False

    # check for the OK file
    if not os.path.isfile(args.ok_file):
        msg = "OK file %s not found"%args.ok_file
        logging.error(msg)
        logging.error("Iter %i %s run did not complete successfully"%(args.iter, args.action))
        raise RuntimeError(msg)

    # save the state
    opt.save()
    opt.save_convergence()

    # After setup, the next step should be
    # var4d-theia.py -s start -e end --iter 0 --new forward rc_file
    next_step = 'fwd'
    next_iter = args.iter
    ok_file = os.path.join(qmgr.rcf.get('output.dir'), 'tm5.ok')
    command = command + ' --iter %i --okfile %s --new forward %s'%(next_iter, ok_file, rc_file)
    next_job = True
    first_or_last_fwd = True

if args.action == 'forward':
    opt = Optimizer(r, resume=True, refresh_rc=args.refresh_rc)
    # Is this a new run?
    if args.new:
        opt.Var4Dsetup_fwd()
        first_or_last_dep = True # The next job will be the first departure run, to be submitted with a longer wall clock time if requested

        # check for the OK file
        if not os.path.isfile(args.ok_file):
            msg = "OK file %s not found"%args.ok_file
            logging.error(msg)
            logging.error("Iter %i %s run did not complete successfully"%(args.iter, args.action))
            raise RuntimeError(msg)

        # save the state
        opt.save()
        opt.save_convergence()

        # At the end of a forward run, there is no reason to check convergence
        # The next job should run the command (iter is zero anyway for this fresh forward run)
        # var4d-theia.py -s start -e end --iter 0 --new adjoint rc_file
        next_step = 'dep'
        next_iter = args.iter
        ok_file = os.path.join(qmgr.rcf.get('output.dir'), 'tm5.ok')
        command = command + ' --iter %i --okfile %s --new departure %s'%(next_iter, ok_file, rc_file)
        next_job = True

    else:
        opt.Var4Dstep_check()

        if opt.optim_finished == 0:
            opt.read_xc()
            opt.EvalFunc_pre(opt.state_vec)
            opt.EvalFunc_fwd()
        elif opt.optim_finished == 1:
            opt.finished = True
        elif opt.optim_finished == 2:
            opt.converged = True
            opt.finished = True
            opt.read_xc()
            if opt.last_run_done:
                logging.info('Last run need not be done, simply reading the current state vector for finishing up')
            else:
                logging.info("Optimization complete, running forward and adjoint with final state vector")
                opt.EvalFunc_pre(opt.state_vec)
                opt.EvalFunc_fwd()
                first_or_last_dep = True # The next job will be the last departure run, possibly requiring a longer wall clock time

        # check for the OK file
        if not os.path.isfile(args.ok_file):
            msg = "OK file %s not found"%args.ok_file
            logging.error(msg)
            logging.error("Iter %i %s run did not complete successfully"%(args.iter, args.action))
            raise RuntimeError(msg)

        # save the state
        opt.save()
        opt.save_convergence()

        # The next job should run the command (iter is same between forward and adjoint)
        # var4d-theia.py -s start -e end --iter iter adjoint rc_file
        next_step = 'dep'
        next_iter = args.iter
        ok_file = os.path.join(qmgr.rcf.get('output.dir'), 'tm5.ok')
        command = command + ' --iter %i --okfile %s departure %s'%(next_iter, ok_file, rc_file)
        next_job = True

if args.action == 'departure':
    opt = Optimizer(r, resume=True, refresh_rc=args.refresh_rc)
    opt.EvalFunc_mid()
    # No need to check for an OK file

    # save the state
    opt.save()
    opt.save_convergence()

    next_step = 'adj'
    next_iter = args.iter
    ok_file = os.path.join(qmgr.rcf.get('output.dir'), 'tm5.ok')
    if args.new:
        command = command + ' --iter %i --okfile %s --new adjoint %s'%(next_iter, ok_file, rc_file)
    else:
        command = command + ' --iter %i --okfile %s adjoint %s'%(next_iter, ok_file, rc_file)
    next_job = True

if args.action == 'adjoint':
    opt = Optimizer(r, resume=True, refresh_rc=args.refresh_rc)
    # Is this a new run?
    if args.new:
        opt.Var4Dsetup_adj()

    else:
        if opt.optim_finished == 0:
            opt.EvalFunc_adj()
            opt.EvalFunc_post()
            opt.write_gc()
        elif opt.optim_finished == 2:
            if not opt.last_run_done:
                opt.EvalFunc_adj()
                opt.EvalFunc_post()
                opt.write_gc()
            opt.read_eigsys()

    # check for the OK file
    if not os.path.isfile(args.ok_file):
        msg = "OK file %s not found"%args.ok_file
        logging.error(msg)
        logging.error("Iter %i %s run did not complete successfully"%(args.iter, args.action))
        raise RuntimeError(msg)

    # save the state
    opt.save()
    opt.save_convergence()

    # At the end of an adjoint run, we do need to check for convergence, even if it's a new run
    finished = opt.converged or opt.finished
    # If we have finished but not converged, that's an error
    if finished and not opt.converged:
        msg = '4DVAR did not converge successfully'
        logging.error(msg)
        raise RuntimeError(msg)

    ret_dict = checkConvergenceMakeFwd(opt)
    next_step = ret_dict['next_step']
    next_iter = ret_dict['next_iter']
    ok_file   = ret_dict['ok_file']
    command   = ret_dict['command']
    next_job = True
    #if next_step == 'fwd' and opt.optim_finished == 2:
    #    first_or_last_fwd = True # not 100% sure that this detects the last run properly

if args.action == 'finish':
    opt = Optimizer(r, resume=True, refresh_rc=args.refresh_rc)
    opt.Var4Ddone()

    # check for the OK file
    if not os.path.isfile(args.ok_file):
        msg = "OK file %s not found"%args.ok_file
        logging.error(msg)
        logging.error("Iter %i %s run did not complete successfully"%(args.iter, args.action))
        raise RuntimeError(msg)

    else:
        logging.info('VAR4D :: Optimization finished successfully')
        qmgr.sendCompletionEmail(rc_file, start_time, end_time, args.dir_tag)

    next_job = False
    jobs.delete_job(os.path.basename(prog_name), args, rc_file)

# Print info about run time and queue time, upon successful completion
if args.action in ['setup', 'forward', 'departure', 'adjoint', 'finish', 'restart'] and len(args.jobid) > 0:
    job_end = datetime.now()
    try:
        job_dict = qmgr.getJobSpecs(args.jobid)
        queue_time = qmgr.formatTimeDelta(qmgr.getQueueTime(job_dict))
        job_num = args.jobid.split('.')[0]
        run_time = qmgr.formatTimeDelta(job_end-job_start)
        logging.info('Job %s queued for %s, completed in %s'%(job_num, queue_time, run_time))
    except:
        logging.error('Error getting job specs for %s'%args.jobid)

if next_job:

    job_file = qmgr.job_file(next_step, next_iter)
    checkDir(job_file)

    job_res_dict = {}
    # Are we specifying a custom account?
    if 'account' in resource_list:
        job_res_dict['W'] = qmgr.modifyResList(next_step, 'W', group_list=resource_list['account'])
        #job_res_dict['A'] = resource_list['account']
        resource_list.pop('account')

    # Should we run in a specific queue?
    if 'queue' in resource_list:
        job_res_dict['q'] = resource_list['queue']
        resource_list.pop('queue')

    modify_res_list = ( len(resource_list.keys()) > 0 ) # are there still more resources to modify?
    if modify_res_list:
        if next_step == 'fwd' and 'long_walltime' in resource_list and first_or_last_fwd:
            resource_list['walltime'] = resource_list['long_walltime']
            resource_list.pop('long_walltime')

        if next_step == 'setup' and 'setuptime' in resource_list:
            resource_list['walltime'] = resource_list['setuptime']
            resource_list.pop('setuptime')

        if next_step == 'done' and 'done_time' in resource_list:
            resource_list['walltime'] = resource_list['done_time']
            resource_list.pop('done_time')

        if next_step == 'dep':
            if 'dep_time' in resource_list:
                resource_list['walltime'] = resource_list['dep_time']
                resource_list.pop('dep_time')
            if 'long_dep_time' in resource_list and first_or_last_dep:
                resource_list['walltime'] = resource_list['long_dep_time']
                resource_list.pop('long_dep_time')

        # if we are requesting more than 8 hours wall time, change the queue
        if 'walltime' in resource_list and resource_list['walltime'] > 8*3600:
            job_res_dict['q'] = 'long'

        job_res_dict['l'] = qmgr.modifyResList(next_step, 'l', **resource_list)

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

    # On NASA Pleiades, sometimes PBS stops working for a while. In that case, the only option is to keep trying
    # with long breaks in between and many tries. So we need to change the default retry time of 60 seconds and the
    # default number (10) of tries.
    if qmgr.submitJob(job_command, t_sleep=600, num_tries=20):
        main_job_id = qmgr.submitted_jobid
        logging.info("Iteration %3i : submitted %s run (Job ID = %s)"%(next_iter, next_step, main_job_id))

        if not jobs.replace_add_job(os.path.basename(prog_name), args, rc_file, main_job_id, 'None', next_step, next_iter):
            # Interrupt the job chain
            if not qmgr.deleteJob(main_job_id):
                logging.error('Could not delete job %s, please delete manually'%main_job_id)
            else:
                logging.error('Interrupting job chain because jobs could not be added to the SQL database')
            raise RuntimeError('Could not replace/add job to the SQL database')

    else:
        # Job submission failed
        msg = "Iteration %3i : job file %s could not be submitted"%(next_iter, job_file)
        logging.error(msg)
        err_msg = 'Error at %s\n'%getLineNumber()
        err_msg += '%s\n'%msg
        qmgr.sendErrorEmail(err_msg, rc_file, start_time, end_time, args.dir_tag)
        raise RuntimeError(msg)
