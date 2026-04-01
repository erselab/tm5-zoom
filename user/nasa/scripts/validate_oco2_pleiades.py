#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, rc
sys.dont_write_bytecode = True
if sys.version_info <= rc.MIN_PYTHON_VERSION:
    raise RuntimeError(rc.PYTHON_VERSION_ERROR)

import logging
logging.basicConfig(format='[%(levelname)s] %(message)s', level=logging.INFO)

import os, shutil, errno, glob, tqdm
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

# There can be two positional arguments for the first position, 'initiate' or 'forward'. There is a compulsory positional argument at
# the end, for the rc file. There are also compulsory 'optional' arguments '-s' and '-e'. Finally, there is a truly optional argument
# '--tag' which specifies the folder label for a particular run. The '--tag' argument also specifies the project folder from which to
# copy emissions. There will also be an optional argument to allow the user to override the wall clock time limit.

parser.add_argument('--start', '-s', dest='start_time', nargs=3, type=int, required=True, metavar=('Y','M','D'),
    help='Beginning of simulation time, in form Y(ear) M(month) D(day)')
parser.add_argument('--end',   '-e', dest='end_time',   nargs=3, type=int, required=True, metavar=('Y','M','D'),
    help='End of simulation time, in form Y(ear) M(month) D(day)')

parser.add_argument('--tag', '-t', dest='dir_tag', default='', metavar='Label',
    help='Folder tag to specify project folder from which to copy emissions')
parser.add_argument('--stage', dest='stage', default='apos',
    help='Stage to make mismatches for, choose between apri or apos, default apos')
parser.add_argument('--link-dcycle', dest='link_dcycle', action='store_true', default=False,
    help='Link the emission daily cycle files, usually you do this manually before validation')

parser.add_argument('--tccon', dest='validate_tccon', action='store_true', default=False, help='Produce TCCON cosamples')
parser.add_argument('--point', dest='validate_point', action='store_true', default=False, help='Produce point cosamples')
parser.add_argument('--oco3',  dest='validate_oco3',  action='store_true', default=False, help='Produce OCO3 cosamples')

# Arguments to change the resource list
parser.add_argument('--walltime', dest='wall_time', type=int, metavar='Seconds',
    help='Optional specification of the wall clock limit on the job')
parser.add_argument('--dep-time', dest='dep_time', type=int, metavar='Seconds',
    help='Optional specification of the wall clock limit on the departure calculation step')
parser.add_argument('--threads', dest='threads', type=int, metavar='Threads',
    help='Optional specification of the number of threads')
parser.add_argument('--cpu-model', dest='cpu_model', metavar='CPU model',
    help='Optional specification of the CPU model, choose from sand (Sandy Bridge) or hasw (Haswell)')
parser.add_argument('--account', '-A', dest='account', metavar='ACCT',
    help='Optional specification of account/project to run on, when a user has multiple projects')

parser.add_argument('--iter', dest='iter', type=int, default=0, metavar='I',
    help='Iteration in a 4DVAR chain %s'%ansi.fail('(internal use)'))
parser.add_argument('--okfile', dest='ok_file', default='', metavar='File',
    help='File which signals a successful run %s'%ansi.fail('(internal use)'))
parser.add_argument('--jobid', dest='jobid', default='', metavar='ID',
    help='The PBS ID of the current job %s'%ansi.fail('(internal use)'))

parser.add_argument('action', choices=['initiate', 'forward', 'departure'], metavar='action',
    help='What should I do with the model? Specify %s, %s or %s. Note that you only have to specify initiate normally.'%\
    (ansi.ok('initiate'), ansi.ok('forward'), ansi.ok('departure')))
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

# The basic command, 'tccon_validation.py -s start -e end --jobid ID --stage stage', is common to all stages
command = '%s --start %s --end %s --stage %s --jobid $PBS_JOBID'%(prog_name, start_time_string, end_time_string, args.stage)

# We should validate at least one thing
if not (args.validate_tccon or args.validate_point or args.validate_oco3):
    raise RuntimeError('Need to specify at least one validation, TCCON or point')
if args.validate_tccon:
    command = '%s --tccon'%command
if args.validate_point:
    command = '%s --point'%command
if args.validate_oco3:
    command = '%s --oco3'%command

# Modify PBS options, if needed
resource_list = {}
if args.wall_time is not None:
    resource_list['walltime'] = args.wall_time
    command = command + ' --walltime %i'%(args.wall_time)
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
if args.account is not None:
    resource_list['account'] = args.account
    command = command + ' --account %s'%args.account

modify_res_list = ( len(resource_list.keys()) > 0 )

if len(args.dir_tag) > 0:
    command = command + ' --tag %s'%(args.dir_tag)
else:
    raise ValueError('Even though the --tag flag is called optional, it is compulsory')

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

# Now that we know this job is not running, we can proceed with copying emissions and running forward model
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

if args.action == 'initiate':
    # Get the emission file location by substituting my.project with args.dir_tag
    my_proj_name = r.rcf.get('my.project')
    emis_dir_wo_tag = os.path.split(os.path.dirname(r.emission_file_name))[0]
    emis_src_dir = emis_dir_wo_tag.replace(my_proj_name, args.dir_tag)
    emis_src_file = os.path.join(emis_src_dir, 'emission_%s.nc4'%args.stage)
    emis_dst_file = r.emission_file_name

    if not os.path.exists(emis_src_file):
        raise RuntimeError('%s does not exist'%emis_src_file)

    checkDir(emis_dst_file)
    if os.path.exists(emis_dst_file):
        os.remove(emis_dst_file)
    shutil.copy(emis_src_file, emis_dst_file)
    logging.info('Copied %s to %s'%(emis_src_file, emis_dst_file))

    # Copy/link the daily cycle files
    if args.link_dcycle:
        input_dir_dcycle = os.path.join(r.rcf.get('input.dir').replace(my_proj_name, args.dir_tag), 'emission_cycle')
        output_dir_dcycle = os.path.join(r.rcf.get('input.dir'), 'emission_cycle')
        try:
            os.symlink(input_dir_dcycle, output_dir_dcycle)
        except OSError as e:
            if e.errno == errno.EEXIST:
                logging.warn('%s already exists, removing'%output_dir_dcycle)
                os.remove(output_dir_dcycle)
                os.symlink(input_dir_dcycle, output_dir_dcycle)
            else:
                raise RuntimeError('Trouble creating symlink from %s to %s'%(input_dir_dcycle, output_dir_dcycle))
        logging.info('Symlink from %s points to %s'%(output_dir_dcycle, input_dir_dcycle))

    next_step = 'fwd'
    next_iter = args.iter
    ok_file = os.path.join(r.output_dir, 'tm5.ok')
    command = command + ' --iter %i --okfile %s forward %s'%(next_iter, ok_file, rc_file)

    next_job = True

if args.action == 'forward':
    # Check if the correct rc keys have been set
    if (args.validate_tccon or args.validate_oco3):
        if not (r.rcf.get('output.satellite', 'bool') and r.rcf.get('adjoint.input.satellite', 'bool')):
            raise RuntimeError('TCCON or OCO3 validation will not work without satellite outputs turned on')
    if args.validate_point:
        if not (r.rcf.get('output.point', 'bool') and r.rcf.get('adjoint.input.point', 'bool')):
            raise RuntimeError('Point validation will not work without point outputs turned on')

    r.RunForward()

    # check for the OK file
    if not os.path.isfile(args.ok_file):
        msg = "OK file %s not found"%args.ok_file
        logging.error(msg)
        logging.error("Iter %i %s run did not complete successfully"%(args.iter, args.action))
        raise RuntimeError(msg)

    next_step = 'dep'
    next_iter = args.iter
    if args.validate_tccon:
        ok_file = os.path.join(r.output_dir, 'tccon_comparison_%s.nc4'%args.stage)
    elif args.validate_oco3:
        ok_file = os.path.join(r.output_dir, 'daily-sat-%s'%args.stage, 'summary.ok')
    command = command + ' --iter %i --okfile %s departure %s'%(next_iter, ok_file, rc_file)
    next_job = True

if args.action == 'departure':
    # Import the correct postprocess class
    pst_module = r.rcf.get('my.postprocess.class', default='Postprocess')
    _temp = __import__('Postprocess', fromlist=[pst_module])
    try:
        Postprocess = _temp.__dict__[pst_module]
    except KeyError:
        sys.stderr.write("Class %s not defined in %s\n"%(pst_module,'Postprocess'))
        sys.exit()
    except:
        sys.stderr.write("Unknown error importing %s\n"%pst_module)
        sys.exit()

    p = Postprocess(r)
    my_proj_name = r.rcf.get('my.project')
    my_archive_dir = r.rcf.get('vpp.archive.dir')
    tag_archive_dir = my_archive_dir.replace(my_proj_name, args.dir_tag)

    if args.validate_tccon or args.validate_oco3:
        r.SatDepartures()
    
    if args.validate_tccon:
        p.summarizeTCCON(args.stage)

        # Copy the tccon comparison file over to the archive folder
        tccon_dst_dir = os.path.join(tag_archive_dir, 'outputs')
        if not os.path.isdir(tccon_dst_dir):
            raise RuntimeError('%s is not a folder'%tccon_dst_dir)

        tccon_src_file = os.path.join(r.output_dir, 'tccon_comparison_%s.nc4'%args.stage)
        shutil.copy(tccon_src_file, tccon_dst_dir)
        logging.info('Copied %s to %s'%(tccon_src_file, tccon_dst_dir))
        tccon_src_file = os.path.join(r.output_dir, 'tccon_summary_%s.txt.gz'%args.stage)
        shutil.copy(tccon_src_file, tccon_dst_dir)
        logging.info('Copied %s to %s'%(tccon_src_file, tccon_dst_dir))

    if args.validate_oco3:
        p.daily_sat_summary_files(args.stage)

        # copy the summary files over to the archive folder
        summary_dst_dir = os.path.join(tag_archive_dir, 'outputs', 'oco3_cosamples', 'daily-sat-%s'%args.stage)
        if not os.path.isdir(summary_dst_dir):
            os.makedirs(summary_dst_dir)

        src_pattern = os.path.join(r.output_dir, 'daily-sat-%s'%args.stage, '*.nc')
        src_files = glob.glob(src_pattern)
        for src_file in tqdm.tqdm(src_files, desc='Copying over %s summary files to archive'%args.stage):
            shutil.copy(src_file, summary_dst_dir)

    if args.validate_point:
        r.PointDepartures()
        if args.stage == 'apri':
            p.summarizeObservations('aggregated_obs_prior.nc4')
        elif args.stage == 'apos':
            p.summarizeObservations('aggregated_obs_poste.nc4')
            p.CreateObspackNum_table('CO2')

        dst_dir = os.path.join(tag_archive_dir, 'outputs')
        if not os.path.isdir(dst_dir):
            raise RuntimeError('%s is not a folder'%dst_dir)

        if args.stage == 'apos':
            src_file = os.path.join(r.output_dir, 'obspack_obs_comparison_CO2.nc')
            shutil.copy(src_file, dst_dir)
            logging.info('Copied %s to %s'%(src_file, dst_dir))

    # check for the OK file
    if not os.path.isfile(args.ok_file):
        msg = "OK file %s not found"%args.ok_file
        logging.error(msg)
        logging.error("Iter %i %s run did not complete successfully"%(args.iter, args.action))
        raise RuntimeError(msg)

    else:
        logging.info('TCCON mismatches generated successfully')
        qmgr.sendCompletionEmail(rc_file, start_time, end_time, args.dir_tag)

    next_job = False
    jobs.delete_job(os.path.basename(prog_name), args, rc_file)

# Print info about run time and queue time, upon successful completion
if args.action in ['forward', 'departure'] and len(args.jobid) > 0:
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
    # Do not modify the resource list if the next step is 'setup'
    if modify_res_list:

        if next_step == 'dep' and 'dep_time' in resource_list:
            resource_list['walltime'] = resource_list['dep_time']
            resource_list.pop('dep_time')

        # if we are requesting more than 8 hours wall time, change the queue
        if 'walltime' in resource_list and resource_list['walltime'] > 8*3600:
            job_res_dict['q'] = 'long'

        if 'account' in resource_list:
            job_res_dict['W'] = qmgr.modifyResList(next_step, 'W', group_list=resource_list['account'])
            resource_list.pop('account')

        job_res_dict['l'] = qmgr.modifyResList(next_step, 'l', **resource_list)

    qsub_lines = qmgr.makeJobScript(next_step, command, iter_num=next_iter, **job_res_dict)
    with open(job_file, 'w') as fid:
        fid.writelines(qsub_lines)
    if os.path.exists(ok_file):
        os.remove(ok_file)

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
