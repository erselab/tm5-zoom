#!/usr/bin/env python
# -*- coding: utf-8 -*-

import logging
logging.basicConfig(format='[%(levelname)s] %(message)s', level=logging.INFO)

import sqlite3, os, socket, uuid, operator, sys
from datetime import datetime
import pickle
from collections import defaultdict
from optparse import OptionParser

class JobsDB_sqlite:
    """
    Unlike most civilized computer systems, NOAA restricts wall times to eight hours, which is a killer for 4DVAR flux estimation.
    I have come up with a personal hack, where a script runs in the foreground and submits jobs to the queue. However, there are
    eight frontend nodes, so there could be up to eight tmux sessions, each with a plethora of jobs running, which makes it hard
    for tracking what all I am running (again, if these were submitted to the queue, I could just use qstat, but alas ...). This
    class keeps track of all the jobs that are running on the various frontend nodes. It should provide functionality to add a job
    to a central SQLite database (kept in, say, ~/TM5/running_jobs.sql), check if a certain job is running already, delete a job
    from the database, and print a summary of all running jobs. We will use the python sqlite3 module to store the job info in an
    SQL database.

    The self.db_file will have a table, where each row will be one running process (each process can be a sequence of jobs). The
    columns are, in order,

    command     --> 'var4d_noaa_zeus.py'
    start_time  --> (2003,4,1)
    end_time    --> (2004,5,6)
    restart     --> False (this is optional, and does not occur, e.g., for forward runs)
    dir_tag     --> 'try_24'
    rc_file     --> '/some/random/rc_file.rc'
    started     --> (2015,3,4,16,43)
    UUID        --> 'bd974bd8-6364-4762-a607-0b8c9cc34a04'
    submit_host --> 'tfe08'
    Job_ID      --> '810902'
    Checker_ID  --> '810903'
    iter        --> 34
    step        --> 'fwd'

    Job_ID reflects the ID of the currently running job in the job chain, while Checker_ID reflects the ID of the checker job.
    """
    def __init__(self, db_file=os.path.join(os.environ['SCRATCH'], 'running_jobs.sql')):
        self.db_file = db_file
        dir_name = os.path.dirname(self.db_file)
        if not os.path.isdir(dir_name):
            os.makedirs(dir_name)
        sqlite3.register_adapter(bool, int)
        sqlite3.register_converter("boolean", lambda v: bool(int(v)))

    def sqlite3_connection(self):
        return sqlite3.connect(self.db_file, detect_types=sqlite3.PARSE_DECLTYPES, timeout=10)

    def parse_options(self, command, options, rc_file):
        """
        Take 'command', 'args' and 'rc_file' and create a tuple in the order in which they occur in the sql database.
        'command' is something like 'var4d_noaa_zeus.py', 'options' is a parsed ArgumentParser object, and 'rc_file' is
        the name of an rc file.
        """
        my_comm = os.path.basename(command)
        # python sqlite3 can store datetime objects natively!
        start_time = datetime(*options.start_time)
        end_time = datetime(*options.end_time)

        try:
            restart = options.restart
        except AttributeError:
            restart = False

        dir_tag = options.dir_tag
        rcf = os.path.realpath(rc_file)
        # The 'started', 'UUID' and 'host' fields will be added by other routines, e.g., add_job
        return (my_comm, start_time, end_time, restart, dir_tag, rc_file)

    def check_running(self, command, options, rc_file):
        """
        Check if the command is currently running with the given options. The 'options' argument is something
        that comes out of

        (options, args) = parser.parse_args()

        in one of the main scripts. The command is just the basename portions, e.g., 'run_gradtest.py', while
        the rc_file has the full path. If an identical command is already running, return True, else False.
        """
        job_tuple = self.parse_options(command, options, rc_file)

        if not os.path.exists(self.db_file):
            return False, []

        conn = self.sqlite3_connection()
        curs = conn.cursor()

        # check for command, start_time, end_time, dir_tag and rc_file, but not restart
        match = (job_tuple[0], job_tuple[1], job_tuple[2], job_tuple[4], job_tuple[5])
        curs.execute('select * from my_jobs where command=? and start_time=? and end_time=? and dir_tag=? and rc_file=?', match)
        rows = curs.fetchall()

        if len(rows) > 0:
            queued = True
            job_ids = [(r[9], r[10]) for r in rows]
        else:
            queued = False
            job_ids = []

        conn.close()

        # convert bytes to strings if needed
        job_ids = [[j.decode('utf-8') if isinstance(j,bytes) else j for j in job_id] for job_id in job_ids]

        return queued, job_ids

    def add_job(self, command, options, rc_file, job_id, checker_id, next_step, next_iter, **kwargs):
        """
        Add a job to the list of running jobs. If the job already exists, log an error and return False, i.e.,
        failure. If job can be added successfully, return True, i.e., success.
        """
        # check first if this job is already running
        running, job_ids = self.check_running(command, options, rc_file)
        if running:
            logging.error('Failed to add command %s with rc %s'%(os.path.basename(command), os.path.realpath(rc_file)))
            logging.error('Already queued/running with IDs %s'%', '.join(job_ids[0]))
            return False

        job_tuple = self.parse_options(command, options, rc_file)
        # add the started, UUID, submit_host, Job_ID, Checker_ID, iter and step columns

        submit_host = socket.gethostname()
        if 'started' in kwargs:
            started = kwargs['started']
        else:
            started = datetime.now()

        if 'UUID' in kwargs:
            my_uuid = kwargs['UUID']
        else:
            my_uuid = str(uuid.uuid4())

        job_tuple = job_tuple + (started, my_uuid, submit_host, job_id, checker_id, next_iter, next_step)

        # if file does not exist already, need to initialize table
        initial = not os.path.isfile(self.db_file)

        sqlite3.register_adapter(bool, int)
        sqlite3.register_converter("boolean", lambda v: bool(int(v)))

        conn = self.sqlite3_connection()
        curs = conn.cursor()

        if initial:
            curs.execute('create table my_jobs \
                (command text, start_time timestamp, end_time timestamp, restart boolean, dir_tag text, rc_file text, \
                started timestamp, UUID text, submit_host text, Job_ID text, Checker_ID text, iter integer, step text)')

        curs.execute('insert into my_jobs values (?,?,?,?,?,?,?,?,?,?,?,?,?)', job_tuple)

        conn.commit()
        conn.close()

        return True

    def replace_job(self, command, options, rc_file, job_id, checker_id, next_step, next_iter):
        # replace an existing row by a new row, happens when a job reaches the next step
        # check first if this job is already running
        running, job_ids = self.check_running(command, options, rc_file)
        if not running:
            logging.error('%s with rc file %s between %s and %s is not currently in the database'%\
                (os.path.basename(command), os.path.realpath(rc_file), options.start_time.strftime("%Y-%m-%d"), \
                options.end_time.strftime("%Y-%m-%d")))
            return False

        # We want to keep a constant UUID (and some other specs) for a job chain
        job_spec = self.get_job_specs(command, options, rc_file)
        prev_dict = {'UUID': job_spec['UUID'], 'started': job_spec['started']}

        # First, delete the existing job
        if not self.delete_job(command, options, rc_file):
            logging.error('Could not delete old job to replace it with the new job')
            return False

        if not self.add_job(command, options, rc_file, job_id, checker_id, next_step, next_iter, **prev_dict):
            logging.error('Error adding %s with rc file %s between %s and %s'%\
                (os.path.basename(command), os.path.realpath(rc_file), options.start_time.strftime("%Y-%m-%d"), \
                options.end_time.strftime("%Y-%m-%d")))
            return False

        return True

    def replace_add_job(self, command, options, rc_file, job_id, checker_id, next_step, next_iter):
        running, job_ids = self.check_running(command, options, rc_file)
        if not running:
            status = self.add_job(command, options, rc_file, job_id, checker_id, next_step, next_iter)
        else:
            status = self.replace_job(command, options, rc_file, job_id, checker_id, next_step, next_iter)

        return status

    def get_job_specs(self, command, options, rc_file):
        job_tuple = self.parse_options(command, options, rc_file)

        if not os.path.exists(self.db_file):
            return ''

        conn = self.sqlite3_connection()
        curs = conn.cursor()

        # check for command, start_time, end_time, dir_tag and rc_file, but not restart
        match = (job_tuple[0], job_tuple[1], job_tuple[2], job_tuple[4], job_tuple[5])
        curs.execute('select * from my_jobs where command=? and start_time=? and end_time=? and dir_tag=? and rc_file=?', match)
        rows = curs.fetchall()

        # what are the column names?
        col_names = [t[0] for t in curs.description]

        if len(rows) == 1:
            job_spec = dict(list(zip(col_names, rows[0])))
        else:
            conn.close()
            raise RuntimeError("Expecting only one job to match, matched %i instead"%len(rows))

        conn.close()

        return job_spec

    def delete_job(self, command, options, rc_file):
        """
        A job has been completed or has aborted, so delete it from the list of running jobs.
        """
        job_tuple = self.parse_options(command, options, rc_file)

        if not os.path.exists(self.db_file):
            logging.error('Database file %s not found'%self.db_file)
            return False

        running, hosts = self.check_running(command, options, rc_file)
        if not running:
            logging.error('Command is not known to be running on any host')
            return False

        conn = self.sqlite3_connection()
        curs = conn.cursor()

        # check for command, start_time, end_time, dir_tag and rc_file, but not restart
        match = (job_tuple[0], job_tuple[1], job_tuple[2], job_tuple[4], job_tuple[5])
        curs.execute('delete from my_jobs where command=? and start_time=? and end_time=? and dir_tag=? and rc_file=?', match)
        rows_deleted = conn.total_changes

        conn.commit()
        conn.close()

        if rows_deleted == 1:
            return True
        else:
            logging.error('Was expecting to delete one job, deleted %i instead'%rows_deleted)
            return False

    def get_uuid_jobid(self):
        # Return a dictionary with UUIDs as keys and job ids as values
        if not os.path.exists(self.db_file):
            return {}

        conn = self.sqlite3_connection()
        curs = conn.cursor()

        curs.execute('select * from my_jobs')
        rows = curs.fetchall()

        # what are the column names?
        col_names = [t[0] for t in curs.description]

        conn.close()

        ret_dict = defaultdict(list)

        for job_row in rows:
            job_spec = dict(list(zip(col_names, job_row)))
            ret_dict[job_spec['UUID']].append(job_spec['Job_ID'])
            ret_dict[job_spec['UUID']].append(job_spec['Checker_ID'])

        return ret_dict

    def print_jobs(self):
        """
        Print a summary of all known running jobs, sorted by their host names
        """
        if not os.path.exists(self.db_file):
            return

        conn = self.sqlite3_connection()
        curs = conn.cursor()

        curs.execute('select * from my_jobs')
        rows = curs.fetchall()

        # what are the column names?
        col_names = [t[0] for t in curs.description]

        conn.close()

        # no need to sort by host, because submit_host can be anything
        # better to sort by file/script
        jobs_by_file = defaultdict(list)
        for job_row in rows:
            job_spec = dict(list(zip(col_names, job_row)))
            file_name = job_spec['command']
            jobs_by_file[file_name].append(job_spec)

        # now print all jobs
        for file_name in sorted(jobs_by_file.keys()):
            jobs = jobs_by_file[file_name] # jobs is a list of dictionaries
            num_jobs = len(jobs)
            print('======== %2i job(s) running %s ========'%(num_jobs, file_name))
            # Define a sorting order, where jobs are first sorted by the base name of the rc file,
            # then the start time, then the end time, and finally by the dir_tag, if it exists
            sorted_key_list = []
            for job_specs in jobs:
                sorted_key_list.append([os.path.basename(job_specs['rc_file']), job_specs['start_time'], job_specs['end_time'], job_specs['dir_tag'], job_specs['started'], job_specs])
            sorted_key_list.sort(key = operator.itemgetter(0,1,2,3,4))

            for sorted_key in sorted_key_list:
                job_specs = sorted_key[5] # job_specs is a dictionary

                # print the fields one by one, and delete from job_specs

                if job_specs['restart']:
                    runtime_string = '%s to %s (restart)'%\
                        (job_specs['start_time'].strftime("%Y-%m-%d %H:%M"), job_specs['end_time'].strftime("%Y-%m-%d %H:%M"))
                else:
                    runtime_string = '%s to %s'%\
                        (job_specs['start_time'].strftime("%Y-%m-%d %H:%M"), job_specs['end_time'].strftime("%Y-%m-%d %H:%M"))
                print("%20s :  %s"%('model run'.rjust(20), runtime_string))

                print("%20s :  %s"%('rc file'.rjust(20), job_specs['rc_file']))

                print('%20s :  %s'%('initiated'.rjust(20), job_specs['started'].strftime("%c")))
                print('%20s :  %s'%('UUID'.rjust(20), job_specs['UUID']))
                print('%20s :  %s, %s'%('job IDs'.rjust(20), job_specs['Job_ID'], job_specs['Checker_ID']))

                if len(job_specs['dir_tag']) > 0:
                    step_string = 'iter %i of %s run (tag = %s)'%(job_specs['iter'], job_specs['step'], job_specs['dir_tag'])
                else:
                    step_string = 'iter %i of %s run'%(job_specs['iter'], job_specs['step'])
                print('%20s :  %s'%('current step'.rjust(20), step_string))
                print('------------'.rjust(20))

    def del_jobs_on_host(self, hostname):
        """
        Delete all jobs on one host. This is needed, for example, when Zeus help desk says that I'm overloading a node, and I
        can't cleanly kill all jobs on that node. Or, when zeus/theia goes down on one of their unexpected downtimes, and while
        my job dies, my maanger script dies before that, leaving a lot of dead jobs in the database.
        """
        if not os.path.exists(self.db_file):
            return

        conn = self.sqlite3_connection()
        curs = conn.cursor()

        match = (hostname,)
        curs.execute('delete from my_jobs where submit_host=?', match)
        rows_deleted = conn.total_changes

        conn.commit()
        conn.close()

        if rows_deleted > 0:
            logging.info('%i job(s) deleted'%rows_deleted)

    def get_jobid_from_uuid(self, uuid_string):
        if not os.path.exists(self.db_file):
            return []

        conn = self.sqlite3_connection()
        curs = conn.cursor()

        match = (uuid_string,)
        curs.execute('select * from my_jobs where UUID=?', match)
        rows = curs.fetchall()

        # what are the column names?
        col_names = [t[0] for t in curs.description]

        if len(rows) == 1:
            job_spec = dict(list(zip(col_names, rows[0])))
            job_ids = [job_spec['Job_ID'], job_spec['Checker_ID']]
        else:
            job_ids = []

        conn.close()

        return job_ids

    def del_by_uuid(self, uuid_string):
        """
        Delete a job by its UUID
        """
        if not os.path.exists(self.db_file):
            return

        conn = self.sqlite3_connection()
        curs = conn.cursor()

        match = (uuid_string,)
        curs.execute('delete from my_jobs where UUID=?', match)
        rows_deleted = conn.total_changes

        conn.commit()
        conn.close()

        if rows_deleted != 1:
            logging.error('Expected to delete one job, but %i job(s) deleted'%rows_deleted)
