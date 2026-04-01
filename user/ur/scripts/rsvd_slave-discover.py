#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, rc
sys.dont_write_bytecode = True
if sys.version_info <= rc.MIN_PYTHON_VERSION:
    raise RuntimeError(rc.PYTHON_VERSION_ERROR)

import logging, os
logging.basicConfig(format='[%(levelname)s] %(message)s', level=logging.INFO)

import socket
from argparse import ArgumentParser, HelpFormatter
from datetime import datetime

from Utilities import ANSI_Colors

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

parser = ArgumentParser(usage='Usage: %(prog)s <options> action rc-file',
    formatter_class=lambda prog: HelpFormatter(prog,max_help_position=30,width=130))

parser.add_argument('--start', '-s', dest='start_time', nargs=3, type=int, required=True, metavar=('Y','M','D'),
    help='Beginning of simulation time, in form Y(ear) M(month) D(day)')
parser.add_argument('--end',   '-e', dest='end_time',   nargs=3, type=int, required=True, metavar=('Y','M','D'),
    help='End of simulation time, in form Y(ear) M(month) D(day)')

parser.add_argument('--tag', '-t', dest='dir_tag', default='', metavar='Label',
    help='Optional folder tag to separate multiple runs with same start/end times')
parser.add_argument('--members', '-m', dest='num_vectors', type=int, default=0, metavar='Ensemble members',
    help='Number of ensemble members, only needed for last_adj step')
parser.add_argument('--poste-num', dest='poste_num', type=int, default=0,
    help='Tag for posterior emission, used to generate an ensemble of posterior emissions')

parser.add_argument('--assemble-obs', dest='make_obs', metavar='Obs type',
    help='Assemble [point] observations, [sat] observations or [all] observations.')
parser.add_argument('--no-replace-state', dest='save_state', action='store_false', default=True,
    help='Do not save the optimizer state after setup')

parser.add_argument('--okfile', dest='ok_file', default='', metavar='File',
    help='File which signals a successful run %s'%ansi.fail('(internal use)'))

parser.add_argument('--last-step', dest='last_step', action='store_true', default=False,
    help='Flag to denote if this is the last 4DVAR step')

parser.add_argument('--repeat-par', dest='first_par', action='store_false', default=True,
    help='For step par_fwd, set to true if this is not the first instance of par_fwd')

parser.add_argument('--jobid', dest='jobid', default='', metavar='ID',
    help='The SLURM ID of the current job %s'%ansi.fail('(internal use)'))

# With argparse, positional arguments have to be specified as well
parser.add_argument('action', choices=['par_fwd', 'par_adj', 'setup', 'first_fwd', 'last_adj', 'last_fwd', 'apos_ensemb'],
    metavar='action', help='Choose the step of RSVD 4DVAR to run.')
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

from queue_utils_discover import JobSub # not for submitting jobs, just for getting queue and run times for jobs
qmgr = JobSub(rc_file, start_time, end_time)

job_start = datetime.now()
#sys.stderr.write('Step %s invoked on host %s with %s threads\n'%(args.action, socket.gethostname(), os.environ['OMP_NUM_THREADS']))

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
    loggin.error(message)
    raise RuntimeError(message)
except:
    message = "Unknown error importing %s"%optim_module
    logging.error(message)
    raise RuntimeError(message)

r = RunTM5(start_time_tuple, end_time_tuple, args.dir_tag)
opt_resume = (args.action in ['first_fwd'])
opt = Optimizer(r, resume=opt_resume, cleanup=False)

if os.path.exists(args.ok_file):
    os.remove(args.ok_file)

if args.action == 'setup':

    if args.make_obs is not None:
        if args.make_obs in ['point', 'all']:
            r.SetupPointObservations()
        if args.make_obs in ['sat', 'all']:
            r.SetupSatObservations()

    opt.SetupOptimizer()
    if args.save_state:
        opt.save()

if args.action == 'first_fwd':

    opt.First_fwd_and_dep()
    opt.Postprocess_fwd_run('apri')

if args.action == 'par_fwd':

    opt.Precon_and_fwd_par(args.first_par)

if args.action == 'par_adj':

    opt.Departure_and_adj_par()

if args.action == 'last_adj':

    opt.Collect_iterations(args.num_vectors)
    opt.Last_adj_and_poste()

if args.action == 'last_fwd':

    opt.Fwd_run_with_optim_flux()
    opt.Postprocess_fwd_run('apos')

if args.action == 'apos_ensemb':

    opt.Generate_random_poste_flux(args.poste_num)

# check for the OK file
if not os.path.isfile(args.ok_file):
    msg = "OK file %s not found"%args.ok_file
    logging.error(msg)
    logging.error("Step %s with tag %s did not complete successfully"%(args.action, args.dir_tag))
    raise RuntimeError(msg)

job_end = datetime.now()
# Discover is having LDAP issues, and 'squeue' is generating errors like
# slurm_receive_msg: Socket timed out on send/recv operation
# So we (temporarily) create an exception catching mechanism here
try:
    queue_time = qmgr.formatTimeDelta(qmgr.getQueueTime(args.jobid))
    job_num = args.jobid.split('.')[0]
    run_time = qmgr.formatTimeDelta(job_end-job_start)
    logging.info('Job step %s with ID %s queued for %s, completed in %s'%(args.action, job_num, queue_time, run_time))
except RuntimeError:
    logging.error("squeue on %s generated an error, damned LDAP problem again?"%args.jobid)

if args.last_step:
    logging.info('VAR4D :: Optimization finished successfully')
    qmgr.sendCompletionEmail(rc_file, start_time, end_time)
