#!/usr/bin/env python
# -*- coding: utf-8 -*-

import sys, rc
sys.dont_write_bytecode = True
if sys.version_info <= rc.MIN_PYTHON_VERSION:
    raise RuntimeError(rc.PYTHON_VERSION_ERROR)

import os, shutil, glob
import subprocess as sbp
from datetime import datetime
# from optparse import OptionParser, OptionGroup
from argparse import ArgumentParser, HelpFormatter

import smtplib
from email.mime.text import MIMEText

desc_string =  "%(prog)s action rc-file\n\n\
       Var4d PostProcessor (VPP), to aggregate fluxes and flux errors for TM5 4DVAR\n\
       Written by Sourish Basu (July 2013)\n\
       MPI-fied and modified for multiple tracers by Sourish Basu (February 2014)\n\
       Modified for argparse by Sourish Basu (October 2021)"

parser = ArgumentParser(usage=desc_string, formatter_class=lambda prog: HelpFormatter(prog,max_help_position=30,width=100))
parser.add_argument('action', choices=['compile', 'run'], metavar='action', help='Whether to run or compile VPP')
parser.add_argument('rc_file', metavar='rc-file', help='Name of the rc file to run the model')

args = parser.parse_args()

# # We can either choose to only compile or only to run, but not both, and at least one option has to be chosen
# if (options.compile + options.run != 1) or len(args) != 1:
#     parser.print_help()
#     sys.exit(0)

rcfile_in = args.rc_file
# where is this script?
base_dir = os.path.dirname(sys.argv[0])
srcdir = os.path.join(base_dir, 'src')

if not os.path.isfile(rcfile_in):
    sys.stderr.write("%s not found\n"%rcfile_in)
    raise

# where should I put the processed rc file?
rcf = rc.RcFile(rcfile_in)
input_dir = rcf.get('var4d.data.dir') # this is the input folder for this particular run
target_rc = os.path.join(input_dir, 'vpp.rc')
rcf.WriteFile(target_rc)

print("input rc     : %s"%rcfile_in)
print("processed to : %s"%target_rc)
sys.stdout.flush()

rundir = rcf.get('run.dir')
rundir_src = os.path.join(rundir, 'src')
if not os.path.isdir(rundir_src):
    os.makedirs(rundir_src)

exec_name = 'vpp.exe'

cur_dir = os.getcwd()

def joinMakeFiles(makefile_dir, rcfile):
    makefile_pre = os.path.join(makefile_dir, 'Makefile.pre')
    makefile_post = os.path.join(makefile_dir, 'Makefile.post')
    # read the pre lines first
    with open(makefile_pre, 'r') as fid:
        write_lines = fid.readlines()
    # add the compiler specific lines
    make_line = 'FC = %s\n'%rcfile.get('FC')
    write_lines.append(make_line)
    make_line = 'FFLAGS = %s\n'%rcfile.get('FFLAGS')
    write_lines.append(make_line)
    make_line = 'INCS = %s\n'%rcfile.get('INCS')
    write_lines.append(make_line)
    make_line = 'LIBS = %s\n'%rcfile.get('LIBS')
    write_lines.append(make_line)
    # now add the post lines
    with open(makefile_post, 'r') as fid:
        write_lines.extend(fid.readlines())
    # write out the Makefile
    makefile = os.path.join(makefile_dir, 'Makefile')
    with open(makefile, 'w') as fid:
        fid.writelines(write_lines)
    print(makefile)

def sendCompletionEmail(rcfile):
    # We will use python's smtplib to send an email to say that a job has finished successfully
    sender = rcfile.get('my.email.sender')
    receivers = [s.strip() for s in rcfile.get('my.email').split(',')]
    server = rcfile.get('my.smtp.server')
    project_name = rcfile.get('my.project')

    message_string = "VPP job for project %s is done"%project_name

    message = MIMEText(message_string)
    message['Subject'] = 'VPP job complete (%s)'%project_name
    message['From'] = sender

    for receiver in receivers:
        message['To'] = receiver
        s = smtplib.SMTP(server)
        try:
            s.sendmail(sender, receiver, message.as_string())
        except:
            sys.stderr.write('Could not send completion email\n')
        s.quit()

if args.action == 'compile':
    # copy sources
    source_files = glob.glob(os.path.join(srcdir, '*.[fF]90')) + \
        [os.path.join(srcdir, 'Makefile.%s'%stage) for stage in ['pre', 'post']]
    for file_name in source_files:
        sbp.call(['rsync', '-q', file_name, rundir_src])
    # write the Makefile
    joinMakeFiles(rundir_src, rcf)
    # change directory
    os.chdir(rundir_src)
    # compile
    sbp.check_call(['gmake', '-j', exec_name])
    if not os.path.isfile(exec_name):
        sys.stderr.write('%s was not compiled successfully\n'%exec_name)
        raise
    # copy the executable to the run directory
    shutil.copy(exec_name, rundir)
    os.chdir(cur_dir)

if args.action == 'run':
    t1 = datetime.now()
    print("%s started, %s"%(exec_name, t1.strftime('%c')))
    os.chdir(rundir)
    # get the MPI run command
    mpirun = rcf.get('mpirun.command')
    # mpirun will have all the necessary options, e.g., 'mpiexec_mpt -np 24 omplace -nt 12', so we need to split it
    vpp_command = mpirun.split()
    vpp_command.extend([os.path.join(os.getcwd(), exec_name), target_rc])
    # Get around python's thread pinning
    if 'OMP_NUM_THREADS' in os.environ:
        num_cores = os.cpu_count()
        affinity_mask = set(range(num_cores))
        os.sched_setaffinity(0, affinity_mask)
    sbp.check_call(vpp_command)
    os.chdir(cur_dir)
    t2 = datetime.now()
    print("%s done, %s"%(exec_name, t2.strftime('%c')))
    print("Time taken = %s"%(t2-t1))
    # sendCompletionEmail(rcf)
