#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, rc
sys.dont_write_bytecode = True
if sys.version_info <= rc.MIN_PYTHON_VERSION:
    raise RuntimeError(rc.PYTHON_VERSION_ERROR)

import logging
logging.basicConfig(format='[%(levelname)s] %(message)s', level=logging.INFO)

import os, copy
from argparse import ArgumentParser, HelpFormatter
from datetime import datetime
from netCDF4 import Dataset

from Utilities import ANSI_Colors, checkDir

def getLineNumber():
    """
    A function for printing the file name and line number. Primarily used for debugging where a certain crash is occurring.
    Usage: print getLineNumber()
    """
    cf = currentframe()
    filename = getframeinfo(cf).filename
    lineno = cf.f_back.f_lineno
    return 'Line %i of file %s'%(lineno, os.path.basename(filename))

parser = ArgumentParser(usage='Usage: %(prog)s <options> rc-file',
    formatter_class=lambda prog: HelpFormatter(prog,max_help_position=30,width=130))

# The compulsory arguments
parser.add_argument('--start', '-s', dest='start_time', nargs=3, type=int, required=True, metavar=('Y','M','D'),
    help='Beginning of simulation time, in form Y(ear) M(month) D(day)')
parser.add_argument('--end',   '-e', dest='end_time',   nargs=3, type=int, required=True, metavar=('Y','M','D'),
    help='End of simulation time, in form Y(ear) M(month) D(day)')
parser.add_argument('--members', '-m', dest='num_vectors', default=0, type=int, metavar='k', required=True,
    help='Number of ensemble members')

# The optional arguments that do stuff on top of a bare minimum optimization
parser.add_argument('--poste-only', '-p', dest='poste_only', action='store_true', default=False,
    help='Calculate the posterior state vector from already existing parallel runs')
parser.add_argument('--num-hess', '-n', dest='num_hess', type=int, default=1,
    help='The number of times the random vectors are multiplied by the Hessian')
parser.add_argument('--poste-ensemble', dest='poste_num', default=0, type=int, metavar='m',
    help='Number of posterior emissions to make (default none)')
parser.add_argument('--add-members', dest='add_members', action='store_true', default=False,
    help='Add ensemble members to an existing ensemble')
parser.add_argument('--assemble-obs', dest='make_obs', metavar='Obs type',
    help='Assemble [point] observations, [sat] observations or [all] observations.')
parser.add_argument('--no-submit-jobs', '-q', dest='submit_jobs', action='store_false', default=True,
    help='Do not submit the jobs, just write out the job scripts')
parser.add_argument('--hold-jobs', '-H', dest='hold_jobs', action='store_true', default=False,
    help='Submit jobs in a held state, for debugging')

# Modify aspects of the job, like wall clock limits
parser.add_argument('--walltime', dest='wall_time', type=int, metavar='Minutes',
    help='Optional specification of the wall clock limit on a TM5 run')
parser.add_argument('--setuptime', dest='setup_time', type=int, metavar='Minutes',
    help='Optional specification of the wall clock limit on the setup job')
parser.add_argument('--apos-time', dest='apos_time', type=int, metavar='Minutes',
    help='Optional specification of the wall clock time limit for generating posterior emission ensemble')
parser.add_argument('--account', '-A', dest='account', metavar='ACCT',
    help='Optional specification of account/project to run on, when a user has multiple projects')

parser.add_argument('rc_file', metavar='rc-file', help='Name of the rc file to run the model')

args = parser.parse_args()

driver_prog = os.path.realpath(sys.argv[0])
prog_folder = os.path.dirname(driver_prog)
slave_prog = os.path.join(prog_folder, 'rsvd_slave-discover.py')

rc_file = os.path.realpath(args.rc_file)
rcf = rc.RcFile(rc_file)
start_time = datetime(*args.start_time)
end_time = datetime(*args.end_time)

start_time_string = ' '.join(['%i'%x for x in args.start_time])
end_time_string = ' '.join(['%i'%x for x in args.end_time])
start_time_tuple = tuple(args.start_time)
end_time_tuple = tuple(args.end_time)

scripts_dir = os.path.join(rcf.get('my.home'), 'base', 'scripts')
sys.path.append(scripts_dir)

from queue_utils_discover import JobSub
# Create a JobSub instance
qmgr = JobSub(rc_file, start_time, end_time)

"""
A complete 4DVAR job will proceed as follows:

1. The first job, on a single node, is going to execute

rsvd_slave-discover.py -s Y M D -e Y M D --assemble-obs obs_type --okfile /path/to/emission.nc4 setup rc_file.rc

2. The second job, also on a single node, is going to execute

rsvd_slave-discover.py -s Y M D -e Y M D --okfile /path/to/tm5.ok first_fwd rc_file.rc

3. The third job, on a bunch of nodes, is going to execute the set

rsvd_slave-discover.py -s Y M D -e Y M D --tag 001 --okfile /path/to/tm5.ok par_fwd rc_file.rc
rsvd_slave-discover.py -s Y M D -e Y M D --tag 002 --okfile /path/to/tm5.ok par_fwd rc_file.rc
...
...
rsvd_slave-discover.py -s Y M D -e Y M D --tag N --okfile /path/to/tm5.ok par_fwd rc_file.rc

4. The fourth job, also on a bunch of nodes, is going to execute the set

rsvd_slave-discover.py -s Y M D -e Y M D --tag 001 --okfile /path/to/tm5.ok par_adj rc_file.rc
rsvd_slave-discover.py -s Y M D -e Y M D --tag 002 --okfile /path/to/tm5.ok par_adj rc_file.rc
...
...
rsvd_slave-discover.py -s Y M D -e Y M D --tag N --okfile /path/to/tm5.ok par_adj rc_file.rc

5. The fifth job, on a single node, is going to execute

rsvd_slave-discover.py -s Y M D -e Y M D --members N --okfile /path/to/tm5.ok last_adj rc_file.rc

6. Finally, the sixth job, on a single node, is going to execute

rsvd_slave-discover.py -s Y M D -e Y M D --okfile /path/to/tm5.ok last_fwd rc_file.rc

7. Optionally, the seventh job, on a bunch of nodes, is going to execute

rsvd_slave-discover.py -s Y M D -e Y M D --okfile /path/to/emission_instance_XXX.nc apos_ensemb rc_file.rc

But this last step is not going to be submitted automatically.
"""

base_command = '%s --start %s --end %s --jobid $SLURM_JOB_ID'%(slave_prog, start_time_string, end_time_string)
setup_jobargs = {}
run_jobargs = {}
apos_jobargs = {}

if args.account is not None:
    setup_jobargs['A'] = args.account
    run_jobargs['A'] = args.account
    apos_jobargs['A'] = args.account

if args.wall_time is not None:
    run_jobargs['t'] = args.wall_time

if args.setup_time is not None:
    setup_jobargs['t'] = args.setup_time

if args.apos_time is not None:
    apos_jobargs['t'] = args.apos_time

base_job_command = [qmgr.rcf.get('queue')]
if args.hold_jobs:
    base_job_command.append('-H')

# Set up the job steps to be submitted and the dependency tree
if args.poste_only:
    job_step_num = [0,1,2,3]
    job_step_name = ['setup', 'first_fwd', 'last_adj', 'last_fwd']
    job_step_depends = {1: [0], 2: [1], 3: [2]}
else:
    job_step_num = [0,1]
    job_step_name = ['setup', 'first_fwd']
    job_step_depends = {1: [0]} # setup does not depend on anything
    istep = 2 # 0 and 1 are taken care of
    for i in range(args.num_hess):
        job_step_num.append(istep)
        job_step_name.append('par_fwd')
        #if i == 0:
            #job_step_depends[istep] = [0] # the first par_fwd depends only on the setup
        #else:
            #job_step_depends[istep] = [istep-1] # subsequent par_fwd steps depend on the previous par_adj step
        job_step_depends[istep] = [istep-1]
        istep += 1
        job_step_num.append(istep)
        job_step_name.append('par_adj')
        #if i == 0:
            #job_step_depends[istep] = [1,2] # first par_adj depends on first_fwd and the first par_fwd
        #else:
            #job_step_depends[istep] = [istep-1] # subsequent par_adj steps depend on the previous par_fwd step
        job_step_depends[istep] = [istep-1]
        istep += 1
    job_step_num.append(istep)
    job_step_name.append('last_adj')
    job_step_depends[istep] = [istep-1]
    istep += 1
    job_step_num.append(istep)
    job_step_name.append('last_fwd')
    job_step_depends[istep] = [istep-1]
    istep += 1

# If we're adding more ensemble members to a completed run, we need to re-run the first fwd run. Otherwise, the tangent
# linear will be calculated by subtracting the posterior of the finished run. We could in theory skip the setup step and
# simply copy the prior emissions and parameters over to the current file, but it's just cleaner to redo the setup. The
# setup takes the least amount of time out of all steps anyway. So we can't skip any steps if we're adding members. On
# the other hand, if we're calculating the posterior solution from existing parallel runs, such as we might do if we
# had done (say) 200 vectors, but wanted to know what the solution would be with (say) 100 vectors, then we only need to
# call last_adj and subsequent steps with the correct number of members.

submit_steps = copy.deepcopy(job_step_num)
last_step = submit_steps[-1]
# If we want to generate an apos ensemble of emissions, we will not automatically submit that job, but we will write out the job file
if args.poste_num > 0:
    job_step_num.append(istep)
    job_step_name.append('apos_ensemb')

# If we are adding ensemble members to an existing ensemble, we need to know how many members are already there
if args.add_members:
    mat_file = os.path.join(qmgr.rcf.get('output.dir'), 'relevant_matrices.nc')
    with Dataset(mat_file, 'r') as fid:
        current_members = len(fid.dimensions['k'])
else:
    current_members = 0
new_members = args.num_vectors
total_members = current_members + new_members

job_id = {}
first_par_done = False

for istep, job_step in zip(job_step_num, job_step_name):

    if job_step in ['setup']:
        ok_file = qmgr.rcf.get('PyShell.em.filename')
    elif job_step in ['first_fwd', 'last_adj', 'last_fwd']:
        ok_file = os.path.join(qmgr.rcf.get('output.dir'), 'tm5.ok')
    elif job_step in ['par_fwd', 'par_adj']:
        ok_file = os.path.join(qmgr.rcf.get('output.dir'), '${TAG}', 'tm5.ok')
    elif job_step in ['apos_ensemb']:
        ok_file = os.path.join(qmgr.rcf.get('output.dir'), 'apos_ensemble', 'emission_instance_%s.nc'%'${TAG}')
    command_line = '%s --okfile %s'%(base_command, ok_file)

    if job_step in ['setup'] and args.make_obs is not None:
        command_line = '%s --assemble-obs %s'%(command_line, args.make_obs)
    if job_step in ['setup'] and args.add_members:
        command_line = '%s --no-replace-state'%command_line
    if job_step in ['par_fwd']:
        if first_par_done:
            command_line = '%s --repeat-par'%command_line
        else:
            first_par_done = True
    if job_step in ['par_fwd', 'par_adj']:
        command_line = command_line + ' --tag ${TAG}'
    if job_step in ['last_adj']:
        command_line = command_line + ' --members %i'%total_members
    if job_step in ['apos_ensemb']:
        command_line = command_line + ' --poste-num ${TAG}'

    if istep == last_step:
        command_line = command_line + ' --last-step'

    command_line = '%s %s %s'%(command_line, job_step, rc_file)

    jobargs = {}
    if job_step in ['setup']:
        jobargs.update(setup_jobargs)
    elif job_step in ['apos_ensemb']:
        jobargs.update(apos_jobargs)
    else:
        jobargs.update(run_jobargs)

    if job_step in ['par_fwd', 'par_adj']:
        jobargs['array'] = '%i-%i'%(current_members+1, total_members)

    if job_step in ['apos_ensemb']:
        jobargs['array'] = '1-%i'%args.poste_num

    if istep in job_step_depends.keys() and args.submit_jobs:
        dep_string = ['afterok'] + [job_id[s] for s in job_step_depends[istep]]
        dep_string = ':'.join(dep_string)
        jobargs['dependency'] = dep_string

    job_file = os.path.join(qmgr.rcf.get('output.dir'), 'jb', 'jobfile.%02i.%s'%(istep,job_step))
    checkDir(job_file)
    job_lines = qmgr.Make_RSVD_job_script(job_step, command_line, **jobargs)
    with open(job_file, 'w') as fid:
        fid.writelines(job_lines)

    if args.submit_jobs and (istep in submit_steps):
        job_command = base_job_command + [job_file]
        if qmgr.submitJob(job_command):
            job_id[istep] = qmgr.submitted_jobid
            logging.info("Submitted step %s (Job ID = %s)"%(job_step, job_id[istep]))
        else:
            # Job submission failed
            msg = "Job file %s could not be submitted"%job_file
            logging.error(msg)
            err_msg = 'Error at %s\n'%getLineNumber()
            err_msg += '%s\n'%msg
            qmgr.sendErrorEmail(err_msg, rc_file, start_time, end_time, '')
            raise RuntimeError(msg)
    else:
        print('Job to be submitted: %s'%job_file)
