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
from netCDF4 import Dataset

from Utilities import ANSI_Colors, checkDir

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

pos_grp = parser.add_argument_group('action and configuration')
pos_grp.add_argument('action',
    choices=['initiate', 'par_fwd', 'par_adj', 'setup', 'first_fwd', 'last_adj', 'last_fwd', 'apos_ensemb', 'collect_iters', 'calc_poste'],
    metavar='action', help='Choose the step of RSVD 4DVAR to run (user only needs to initiate).')
pos_grp.add_argument('rc_file', metavar='rc-file', help='Name of the rc file to run the model')

req_grp = parser.add_argument_group('required')
req_grp.add_argument('--start', '-s', dest='start_time', nargs=3, type=int, required=True, metavar=('Y','M','D'),
    help='Beginning of simulation time, in form Y(ear) M(month) D(day)')
req_grp.add_argument('--end',   '-e', dest='end_time',   nargs=3, type=int, required=True, metavar=('Y','M','D'),
    help='End of simulation time, in form Y(ear) M(month) D(day)')

setup_grp = parser.add_argument_group('setup')
setup_grp.add_argument('--assemble-obs', dest='make_obs', metavar='obs_type',
    help='Assemble [point] observations, [sat] observations or [all] observations.')

par_grp = parser.add_argument_group('ensemble')
par_grp.add_argument('--members', '-m', dest='num_vectors', default=0, type=int, metavar='k', required=True,
    help='Number of ensemble members')
par_grp.add_argument('--poste-num', dest='poste_num', default=0, type=int, metavar='m',
    help='Number of posterior emissions to make (default 0)')
par_grp.add_argument('--add-members', dest='add_members', action='store_true', default=False,
    help='Add ensemble members to an existing ensemble')

job_grp = parser.add_argument_group('job parameters')
job_grp.add_argument('--walltime', dest='wall_time', type=int, metavar='Minutes',
    help='Optional specification of the wall clock limit on a TM5 run')
job_grp.add_argument('--setuptime', dest='setup_time', type=int, metavar='Minutes',
    help='Optional specification of the wall clock limit on the setup job')
job_grp.add_argument('--apos-time', dest='apos_time', type=int, metavar='Minutes',
    help='Optional specification of the wall clock time limit for generating posterior emission ensemble')
job_grp.add_argument('--account', '-A', dest='account',
    help='Optional specification of account/project to run on, when a user has multiple projects')
job_grp.add_argument('--hold-jobs', '-H', dest='hold_jobs', action='store_true', default=False,
    help='Submit jobs in a held state, for debugging')

mod_grp = parser.add_argument_group('modify default job chain')
mod_grp.add_argument('--poste-only', '-p', dest='poste_only', action='store_true', default=False,
    help='Calculate the posterior state vector from already existing parallel runs')
mod_grp.add_argument('--num-hess', '-n', dest='num_hess', type=int, default=1,
    help='The number of times the random vectors are multiplied by the Hessian')
mod_grp.add_argument('--gen-poste-ensemble', '-g', dest='gen_poste', action='store_true', default=False,
    help='Generate an ensemble of posterior states for a completed inversion')

int_grp = parser.add_argument_group('generated internally')
int_grp.add_argument('--okfile', dest='ok_file', default='', metavar='File',
    help='File which signals a successful run %s'%ansi.fail('(internal use)'))
int_grp.add_argument('--istep', dest='istep', type=int, default=0,
    help='The step number of the current job in the job chain')
int_grp.add_argument('--ihess', dest='ihess', type=int, default=1,
    help='The iteration of Hessian multiplication')
#int_grp.add_argument('--repeat-par', dest='first_par', action='store_false', default=True,
    #help='For step par_fwd, set to true if this is not the first instance of par_fwd')
int_grp.add_argument('--jobid', '-j', dest='jobid', default='', metavar='ID',
    help='The SLURM ID of the current job %s'%ansi.fail('(internal use)'))
int_grp.add_argument('--no-replace-state', dest='save_state', action='store_false', default=True,
    help='Do not save the optimizer state after setup')
int_grp.add_argument('--tag', '-t', dest='dir_tag', default='',
    help='Folder tag to separate ensemble members')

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

# The basic command, 'var4d-rsvd-discover.py -s start -e end -j ID -m members', is common to all stages
command = '%s -s %s -e %s -j $SLURM_JOB_ID -m %i'%(prog_name, start_time_string, end_time_string, args.num_vectors)

# Add job chain modifier options
if args.poste_only:
    command = command + ' -p'
if args.gen_poste:
    command = command + ' -g'
    if args.poste_num <= 0:
        raise ValueError('Posterior ensemble size has to be positive')
if args.num_hess > 1:
    command = command + ' -n %i'%args.num_hess

# Add job submission modifier options
if args.wall_time is not None:
    command = command + ' --walltime %i'%args.wall_time
if args.setup_time is not None:
    command = command + ' --setuptime %i'%args.setup_time
if args.poste_num > 0 and args.apos_time is not None:
    command = command + ' --apos-time %i'%args.apos_time
if args.account is not None:
    command = command + ' -A %s'%args.account
if args.hold_jobs:
    command = command + ' -H'

# Make a dictionary of OK files classified by job step
ok_file = {
    'setup'         : qmgr.rcf.get('PyShell.em.filename'),
    'first_fwd'     : os.path.join(qmgr.rcf.get('output.dir'), 'tm5.ok'),
    'last_adj'      : os.path.join(qmgr.rcf.get('output.dir'), 'tm5.ok'),
    'last_fwd'      : os.path.join(qmgr.rcf.get('output.dir'), 'tm5.ok'),
    'par_fwd'       : os.path.join(qmgr.rcf.get('output.dir'), '${TAG}', 'tm5.ok'),
    'par_adj'       : os.path.join(qmgr.rcf.get('output.dir'), '${TAG}', 'tm5.ok'),
    'apos_ensemb'   : os.path.join(qmgr.rcf.get('output.dir'), 'apos_ensemble', 'emission_instance_%s.nc'%'${TAG}'),
    'collect_iters' : os.path.join(qmgr.rcf.get('output.dir'), 'relevant_matrices.nc'),
    'calc_poste'    : os.path.join(qmgr.rcf.get('output.dir'), 'update.ok'),
    }

# By default
next_hess = args.ihess

# If we are adding ensemble members to an existing ensemble, we need to know how many members are already there
if args.add_members:
    command = command + ' --add-members'
    mat_file = os.path.join(qmgr.rcf.get('output.dir'), 'relevant_matrices.nc')
    with Dataset(mat_file, 'r') as fid:
        current_members = len(fid.dimensions['n_members'])
else:
    current_members = 0
new_members = args.num_vectors
total_members = current_members + new_members

# If we're initiating a 4DVAR from one of the front end nodes no need to do much. Just write a job script,
# submit it, and exit.
if args.action == 'initiate':

    # if we just want to generate a posterior ensemble of emissions from an existing completed inversion, then we need
    # to execute collect_iters and apos_ensemb.
    if args.gen_poste:
        next_step = 'collect_iters'

    else:
        next_step = 'setup'
        if args.make_obs is not None:
            command = command + ' --assemble-obs %s'%args.make_obs
        if args.add_members or args.poste_only:
            command = command + ' --no-replace-state'

    next_iter = 0
    next_job = True

else:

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

        next_step = 'first_fwd'
        next_job = True

    if args.action == 'first_fwd':

        opt.First_fwd_and_dep()
        opt.Postprocess_fwd_run('apri')

        if args.poste_only:
            next_step = 'collect_iters'
        else:
            next_step = 'par_fwd'
        next_job = True

    if args.action == 'par_fwd':

        opt.Precon_and_fwd_par(args.ihess == 1)

        next_step = 'par_adj'
        next_job = True

    if args.action == 'par_adj':

        opt.Departure_and_adj_par()

        if args.ihess < args.num_hess:
            next_step = 'par_fwd'
            next_hess = next_hess + 1
        else:
            next_step = 'collect_iters'
        next_job = True

    if args.action == 'collect_iters':

        opt.Collect_iterations(total_members)

        if args.gen_poste:
            next_step = 'apos_ensemb'
        else:
            next_step = 'last_adj'
        next_job = True

    if args.action == 'last_adj':

        opt.Last_adj()

        next_step = 'calc_poste'
        next_job = True

    if args.action == 'calc_poste':

        opt.Calculate_poste()

        next_step = 'last_fwd'
        next_job = True

    if args.action == 'last_fwd':

        opt.Fwd_run_with_optim_flux()
        opt.Postprocess_fwd_run('apos')
        opt.writeOptimStateFromEmis()

        if args.poste_num > 0:
            next_step = 'apos_ensemb'
            next_job = True # to write (but not submit) the job script for generating posterior flux ensemble
        else:
            next_job = False

    if args.action == 'apos_ensemb':

        opt.Generate_random_poste_flux(args.poste_num, add_to_poste=not args.gen_poste)

        next_job = False

    # check for the OK file
    if not os.path.isfile(args.ok_file):
        msg = "OK file %s not found"%args.ok_file
        logging.error(msg)
        logging.error("Step %s with tag %s did not complete successfully"%(args.action, args.dir_tag))
        raise RuntimeError(msg)

    next_iter = args.istep + 1 # holds if this step is not initiate

    job_end = datetime.now()
    try:
        queue_time = qmgr.formatTimeDelta(qmgr.getQueueTime(args.jobid))
        job_num = args.jobid.split('.')[0]
        run_time = qmgr.formatTimeDelta(job_end-job_start)
        logging.info('Job step %s with ID %s queued for %s, completed in %s'%(args.action, job_num, queue_time, run_time))
    except RuntimeError:
        logging.error("squeue on %s generated an error, damned LDAP problem again?"%args.jobid)

if args.action == 'last_fwd':
    logging.info('VAR4D :: Optimization finished successfully')
    qmgr.sendCompletionEmail(rc_file, start_time, end_time)

if args.action in ['par_fwd', 'par_adj']:
    # only the last member of the ensemble should submit the next job
    last_tag = '%03i'%total_members
    next_job = next_job and (last_tag == os.environ['TAG'])
    this_jobid = os.environ['SLURM_ARRAY_JOB_ID']
else:
    this_jobid = args.jobid

# If for some reason we want to have the functionality of creating the next job step but not submitting it, we can do
# that by having a separate boolean called 'submit_job', which for now is identical to next_job.
submit_job = next_job

if next_job:
    if next_step in ['par_fwd', 'par_adj']:
        command = command + ' --tag ${TAG}'
    if args.poste_num > 0:
        if next_step in ['apos_ensemb']:
            command = command + ' --poste-num ${TAG}'
        else:
            command = command + ' --poste-num %i'%args.poste_num

    command = command + ' --istep %i --ihess %i --okfile %s %s %s'%(next_iter, next_hess, ok_file[next_step], next_step, rc_file)

    job_file = os.path.join(qmgr.rcf.get('output.dir'), 'jb', 'jobfile.%02i.%s'%(next_iter,next_step))
    checkDir(job_file)

    jobargs = {}
    if args.account is not None:
        jobargs['A'] = args.account
    if args.wall_time is not None and next_step in ['first_fwd', 'par_fwd', 'par_adj', 'last_adj', 'last_fwd']:
        jobargs['t'] = '%s'%args.wall_time
    if args.setup_time is not None and next_step in ['setup', 'collect_iters']:
        jobargs['t'] = '%s'%args.setup_time
    if args.apos_time is not None and next_step in ['apos_ensemb', 'calc_poste']:
        jobargs['t'] = '%s'%args.apos_time

    if next_step in ['par_fwd', 'par_adj']:
        jobargs['array'] = '%i-%i'%(current_members+1, total_members)
    if next_step in ['apos_ensemb']:
        jobargs['array'] = '1-%i'%args.poste_num

    # all steps other than setup depend on the previous (i.e., this) step
    # if next_step not in ['setup']:
    if next_iter > 0:
        jobargs['dependency'] = 'afterok:%s'%this_jobid

    job_lines = qmgr.Make_RSVD_job_script(next_step, command, **jobargs)
    with open(job_file, 'w') as fid:
        fid.writelines(job_lines)

    # make symlink called 'jobfile.latest'
    job_sym = os.path.join(os.path.dirname(job_file), 'jobfile.latest')
    if os.path.exists(job_sym):
        os.remove(job_sym)
    os.symlink(os.path.basename(job_file), job_sym)

    if submit_job:
        jobsub_command = qmgr.rcf.get('queue')
        if args.hold_jobs:
            job_command = [jobsub_command, '-H', job_file]
        else:
            job_command = [jobsub_command, job_file]

        if qmgr.submitJob(job_command):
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
