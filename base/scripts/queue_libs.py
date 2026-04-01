#!/usr/bin/env python
# -*- coding: utf-8 -*-

import logging
logging.basicConfig(format='[%(levelname)s] %(message)s', level=logging.INFO)

import sys, os, subprocess, time, uuid
sys.dont_write_bytecode = True

import rc

# Stuff for sending completion email
import smtplib
from email.mime.text import MIMEText

import operator, pickle
from datetime import datetime, timedelta
from collections import defaultdict
from copy import deepcopy
from netCDF4 import Dataset
from argparse import ArgumentParser, HelpFormatter

from queue_sqlite import JobsDB_sqlite as RunningJobs
from queue_utils import JobUtils

# Sometimes we want to use the functionality of RunningJobs from the command line

retcode_ERROR = 253

def exactly_one(*args):
    return sum( bool(x) for x in args ) == 1

if __name__ == '__main__':

    default_db_file = os.path.join(os.environ['SCRATCH'], 'running_jobs.sql')

    parser = ArgumentParser(usage='Usage: %(prog)s <options> action [UUIDs]', \
        formatter_class=lambda prog: HelpFormatter(prog,max_help_position=30,width=120))

    parser.add_argument('--no-qdel', dest='no_qdel', action='store_true', default=False,\
        help='Do not invoke qdel when deleting a job, just delete from the job list')

    parser.add_argument('action', choices=['list', 'del', 'cleanup'], metavar='action', \
        help='List running job chains (list), delete one job chain by UUID (del), or clean up orphaned chains (cleanup)')
    parser.add_argument('uuid', nargs='*', help='UUIDs of the job chain to operate on', metavar='UUIDs')

    parser.add_argument('--db', dest='sql_db', default=default_db_file, \
        help='SQL DB file where all the job info is stored, defaults to %s'%default_db_file)

    args = parser.parse_args()

    r = RunningJobs(args.sql_db)

    if args.action == 'list':
        r.print_jobs()

    if args.action == 'del':
        if len(args.uuid) == 0:
            sys.stderr.write("You must specify at least one UUID\n")
            sys.exit(retcode_ERROR)
        else:
            jobs = JobUtils()
            for uid in args.uuid:
                job_ids = r.get_jobid_from_uuid(uid)

                if not args.no_qdel:
                    for id in job_ids:
                        if not jobs.deleteJob(id):
                            logging.error('Error deleting job %s, check if it is still running'%id)

                r.del_by_uuid(uid)

    if args.action == 'cleanup':
        jobs_dict = r.get_uuid_jobid()
        jobs = JobUtils()

        for UUID, job_ids in jobs_dict.items():
            valid_uuid = jobs.jobExists(job_ids[0])

            if not valid_uuid:
                if not jobs.deleteJob(job_ids[0]):
                    logging.error('Error deleting job %s, check if it is still running'%job_ids[0])
                r.del_by_uuid(UUID)
                logging.info('Job chain %s deleted'%UUID)
