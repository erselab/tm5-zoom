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
    '--setuptime', dest='setup_time', type=int, metavar='Seconds',
    help='Optional specification of the wall clock limit on the setup step',
    )
g2.add_argument(
    '--dep-time', dest='dep_time', type=int, metavar='Seconds',
    help='Optional specification of the wall clock limit on the departure calculation step',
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

g3.add_argument(
    '--tag', '-t', dest='dir_tag', default='', metavar='Label',
    help='Optional folder tag to separate multiple runs with same start/end times',
    )
g3.add_argument(
    '--init-cond', dest='init_cond', default='ones', metavar='Init condition',
    help='Optional specification of the init condition, defaults to a vector of ones',
    )
g3.add_argument(
    '--assemble-obs', dest='make_obs', metavar='Obs type',
    help='Assemble [point] observations, [sat] observations or [all] observations.',
    )

g4 = parser.add_argument_group('Internal', 'Options used by %(prog)s to pass information between steps ' + ansi.fail('(not to be provided by user)'))

g4.add_argument(
    '--new', '-n', dest='new', action='store_true', default=False,
    help='Specify that a forward/adjoint run is in the first iteration of a gradient test',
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
    choices=['initiate', 'setup', 'forward', 'departure', 'adjoint'],
    help='What should I do with the model? Specify the step of the gradient test, one of %s, %s, %s, %s or %s.'%(
        ansi.ok('setup'), ansi.ok('initiate'), ansi.ok('forward'), ansi.ok('adjoint'), ansi.ok('departure')),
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

# The basic command, 'var4d-pleiades.py -s start -e end --jobid ID', is common to all stages
command = '%s --start %s --end %s --init-cond %s --jobid $PBS_JOBID'%(prog_name, start_time_string, end_time_string, args.init_cond)

# Modify PBS options, if needed
resource_list = {}

if args.wall_time is not None:
    resource_list['walltime'] = args.wall_time
    command = command + ' --walltime %i'%(args.wall_time)
if args.setup_time is not None:
    resource_list['setuptime'] = args.setup_time
    command = command + ' --setuptime %i'%(args.setup_time)
if args.dep_time is not None:
    resource_list['dep_time'] = args.dep_time
    command = command + ' --dep-time %i'%(args.dep_time)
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

# If we're initiating a 4DVAR from one of the front end nodes no need to do much. Just write a job script,
# submit it, and exit. We want '--new forward'.
if args.action == 'initiate':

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
if args.action in ['setup', 'forward', 'departure', 'adjoint']:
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

if args.action == 'setup':

    if args.make_obs is not None:
        if args.make_obs in ['point', 'all']:
            r.SetupPointObservations()
        if args.make_obs in ['sat', 'all']:
            r.SetupSatObservations()

    g = GradientTest(start_time_tuple, end_time_tuple, args.dir_tag)
    g.GradTest_init(init_condition=args.init_cond)

    # check for the OK file
    if not os.path.isfile(args.ok_file):
        msg = "OK file %s not found"%args.ok_file
        logging.error(msg)
        logging.error("Iter %i %s run did not complete successfully"%(args.iter, args.action))
        raise RuntimeError(msg)

    # save the state
    g.save()

    # After setup, the next step should be
    # gradtest-theia.py -s start -e end --iter 0 --new forward rc_file
    next_step = 'fwd'
    next_iter = args.iter
    ok_file = os.path.join(qmgr.rcf.get('output.dir'), 'tm5.ok')
    command = command + ' --iter %i --okfile %s --new forward %s'%(next_iter, ok_file, rc_file)
    next_job = True

if args.action == 'forward':
    g = GradientTest(start_time_tuple, end_time_tuple, args.dir_tag, resume=True)
    if not args.new: # forward run within loop
        g.load_convergence()
    g.GradTest_fwd()

    # check for the OK file
    if not os.path.isfile(args.ok_file):
        msg = "OK file %s not found"%args.ok_file
        logging.error(msg)
        logging.error("Iter %i %s run did not complete successfully"%(args.iter, args.action))
        raise RuntimeError(msg)

    # save the state
    g.save()
    if not args.new: # forward run within loop
        g.save_convergence()

    next_step = 'dep'
    next_iter = args.iter
    ok_file = os.path.join(qmgr.rcf.get('output.dir'), 'tm5.ok')
    # Is this before stepping through alpha?
    if args.new:
        command = command + ' --iter %i --okfile %s --new departure %s'%(next_iter, ok_file, rc_file)
    else:
        command = command + ' --iter %i --okfile %s departure %s'%(next_iter, ok_file, rc_file)
    next_job = True

if args.action == 'departure':
    g = GradientTest(start_time_tuple, end_time_tuple, args.dir_tag, resume=True)
    if not args.new: # departure calculation within loop
        g.load_convergence()
    g.GradTest_dep()
    # No need to check for an OK file

    if args.new:
        g.save()
        next_step = 'adj'
        next_iter = args.iter
        ok_file = os.path.join(qmgr.rcf.get('output.dir'), 'tm5.ok')
        command = command + ' --iter %i --okfile %s adjoint %s'%(next_iter, ok_file, rc_file) # no need to carry around the --new any more
        next_job = True

    else:
        g.calculate_convergence()
        if g.finished:
            if g.converged:
                logging.info("Gradient test finished successfully")
            else:
                logging.info("Gradient test ended in vain")
            next_job = False

        else:
            g.tm5.state_preco = g.x0 - g.alpha*g.tm5.adjoint_state_preco
            g.save()
            g.save_convergence()
            next_step = 'fwd'
            next_iter = args.iter + 1
            ok_file = os.path.join(qmgr.rcf.get('output.dir'), 'tm5.ok')
            command = command + ' --iter %i --okfile %s forward %s'%(next_iter, ok_file, rc_file)
            next_job = True

if args.action == 'adjoint': # in gradient test, the adjoint is run only once
    g = GradientTest(start_time_tuple, end_time_tuple, args.dir_tag, resume=True)
    g.GradTest_adj()

    # check for the OK file
    if not os.path.isfile(args.ok_file):
        msg = "OK file %s not found"%args.ok_file
        logging.error(msg)
        logging.error("Iter %i %s run did not complete successfully"%(args.iter, args.action))
        raise RuntimeError(msg)

    g.GradTest_init_after_adj()
    g.tm5.state_preco = g.x0 - g.alpha*g.tm5.adjoint_state_preco

    # save the state
    g.save()
    g.save_convergence()

    next_step = 'fwd'
    next_iter = args.iter + 1
    ok_file   = os.path.join(qmgr.rcf.get('output.dir'), 'tm5.ok')
    command   = command = command + ' --iter %i --okfile %s forward %s'%(next_iter, ok_file, rc_file)
    next_job = True

# Print info about run time and queue time, upon successful completion
if args.action in ['setup', 'forward', 'departure', 'adjoint'] and len(args.jobid) > 0:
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
        resource_list.pop('account')

    # Should we run in a specific queue?
    if 'queue' in resource_list:
        job_res_dict['q'] = resource_list['queue']
        resource_list.pop('queue')

    modify_res_list = ( len(resource_list.keys()) > 0 ) # are there still more resources to modify?
    if modify_res_list:
        if next_step == 'setup' and 'setuptime' in resource_list:
            resource_list['walltime'] = resource_list['setuptime']
            resource_list.pop('setuptime')

        if next_step == 'dep':
            if 'dep_time' in resource_list:
                resource_list['walltime'] = resource_list['dep_time']
                resource_list.pop('dep_time')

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

    else:
        # Job submission failed
        msg = "Iteration %3i : job file %s could not be submitted"%(next_iter, job_file)
        logging.error(msg)
        err_msg = 'Error at %s\n'%getLineNumber()
        err_msg += '%s\n'%msg
        qmgr.sendErrorEmail(err_msg, rc_file, start_time, end_time, args.dir_tag)
        raise RuntimeError(msg)
