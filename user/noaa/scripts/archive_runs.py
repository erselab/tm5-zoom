#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, os, rc, glob
from datetime import datetime
import subprocess as sbp
from argparse import ArgumentParser, HelpFormatter

parser = ArgumentParser(usage='%(prog)s <options> action rc-file',
    formatter_class=lambda prog: HelpFormatter(prog,max_help_position=30,width=130))

# The 'action' argument can either be 'archive' or 'extract'

parser.add_argument('--rc', dest='rc_file',
    help='TM5 rc file from which to construct paths')
parser.add_argument('--start', '-s', dest='start_time', nargs=3, type=int, metavar=('Y','M','D'),
    help='Beginning of simulation time, in form Y(ear) M(month) D(day)')
parser.add_argument('--end',   '-e', dest='end_time',   nargs=3, type=int, metavar=('Y','M','D'),
    help='End of simulation time, in form Y(ear) M(month) D(day)')
parser.add_argument('--delete', '-d', dest='delete', action='store_true', default=False,
    help='Whether to delete local files after archiving')

# We can specify the paths with an rc file, or just specify the paths
parser.add_argument('--path', dest='path_to_archive',
    help='Path to archive, such as /scratch3/BMC/co2/Sourish.Basu/archive/var4d/CO2/glb3x2/ml60/tropo25/2007010100/2013010100/longterm')
parser.add_argument('--tape-root', dest='tape_root', default='/ESRL/BMC/co2/Permanent/sourish',
    help='Where on HPSS to start the tree (default is /ESRL/BMC/co2/Permanent/sourish)')

parser.add_argument('action', choices=['archive', 'extract'], metavar='action',
    help='Either archive or extract results to/from the HPSS. Archiving deletes both the run folder with all the \
    temporary files, as well as the archive folder. Whether to delete or not is controlled by the --delete option.')

args = parser.parse_args()

# Arguments must be specified either with an rc file, or by specifying the path to archive, but not both
rc_specified = (args.rc_file is not None) and (args.start_time is not None) and (args.end_time is not None)
if args.path_to_archive is not None:
    # path to archive has been specified, so nothing else must be specified
    if (args.rc_file is not None) or (args.start_time is not None) or (args.end_time is not None):
        raise RuntimeError('You have specified the path to archive, so you cannot specify start/end times or the rc file')
else:
    # path to archive needs to be constructed from the rc file
    if (args.rc_file is None) or (args.start_time is None) or (args.end_time is None):
        raise RuntimeError('You must specify the rc file, start time and end time')

if args.path_to_archive is not None:
    scratch = os.environ['SCRATCH']
    if not args.path_to_archive.startswith(scratch):
        raise RuntimeError('%s does not start with %s, do not know how to handle'%(args.path_to_archive, scratch))

    latter_part = args.path_to_archive[len(scratch):]
    if latter_part.startswith(os.sep):
        latter_part = latter_part.lstrip(os.sep)
    tape_file_name = os.path.join(args.tape_root, latter_part+'.tar')
    archive_dir = args.path_to_archive

else:
    rc_file = os.path.realpath(args.rc_file)
    rcf = rc.RcFile(rc_file)
    start_time = datetime(*args.start_time)
    end_time = datetime(*args.end_time)
    start_time_tuple = tuple(args.start_time)
    end_time_tuple = tuple(args.end_time)

    os.environ['pyshell.rc'] = rc_file

    scripts_dir = os.path.join(rcf.get('my.home'), 'base', 'scripts')
    sys.path.append(scripts_dir)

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

    archive_dir = r.rcf.get('vpp.archive.dir')
    tape_dir = r.rcf.get('tape.archive.dir')
    project = r.rcf.get('my.project')

    tape_file_name = os.path.join(tape_dir, '%s.tar'%project)

job_start = datetime.now()

command = ['htar', '-V']
if args.action == 'archive':
    if args.delete:
        command.append('-Hrmlocal')
    command.extend(['-c', '-P', '-f %s'%tape_file_name, archive_dir])

elif args.action == 'extract':
    command.extend(['-x', '-f %s'%tape_file_name])

if args.action == 'extract':
    print 'Extraction not yet implemented'
    sys.exit(0)

p = sbp.Popen(command, stdout=sbp.PIPE, stderr=sbp.PIPE)
out_msg, err_msg = p.communicate()
sys.stdout.write(out_msg + '\n')
sys.stderr.write(err_msg + '\n')
