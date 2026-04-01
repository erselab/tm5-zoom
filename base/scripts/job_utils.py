#!/usr/bin/env python
# -*- coding: utf-8 -*-

import logging
logging.basicConfig(format='[%(levelname)s] %(message)s', level=logging.INFO)

import sys, os
sys.dont_write_bytecode = True

# Stuff for sending completion email
import smtplib
from email.mime.text import MIMEText
import signal, socket, re

# We want the logger to have one format, concise, for info messages, and another format, detailed, for error messages.
# For this, we need to design our own formatter, based on
# http://stackoverflow.com/questions/1343227/can-pythons-logging-format-be-modified-depending-on-the-message-log-level
# Note that this will not work on python3 (there is a solution for python3 at the above URL)
class SpecialFormatter(logging.Formatter):

    def __init__(self, hostname, **kwargs):
        logging.Formatter.__init__(self, **kwargs)
        self.FORMATS = {}
        self.FORMATS[logging.INFO]      = '%(asctime)s [%(levelname)s] %(message)s'
        self.FORMATS[logging.DEBUG]     = '%%(asctime)s [%%(levelname)s] (%s) %%(filename)s:%%(lineno)s %%(message)s'%hostname
        self.FORMATS[logging.ERROR]     = '%%(asctime)s [%%(levelname)s] (%s) %%(filename)s:%%(lineno)s %%(message)s'%hostname
        self.FORMATS[logging.CRITICAL]  = '%%(asctime)s [%%(levelname)s] (%s) %%(filename)s:%%(lineno)s %%(message)s'%hostname
        self.FORMATS['DEFAULT']         = '%(asctime)s :: %(message)s'

    def format(self, record):
        self._fmt = self.FORMATS.get(record.levelno, self.FORMATS['DEFAULT'])
        return logging.Formatter.format(self, record)

class InterruptHandler(object):

    """
    Adds functionality to the Qsub class to handle Ctrl+C. Basically, if I press Ctrl+C, I want
    to kill the currently queued/executing job, THEN exit the python script. Adapted from

    https://gist.github.com/nonZero/2907502
    """

    def __init__(self, sig=signal.SIGINT):
        self.sig = sig

    def __enter__(self):

        def handler(signum, frame):
            self.release()
            self.interrupted = True # only traps the first interrupt

        self.interrupted = False
        self.released = False
        self.original_handler = signal.getsignal(self.sig)

        signal.signal(self.sig, handler)

        return self

    def __exit__(self, type, value, tb):
        self.release()

    def release(self):

        if self.released:
            return False

        signal.signal(self.sig, self.original_handler)
        self.released = True
        return True

class CommonJobOps(object):

    def __init__(self, *args, **kwargs):
        super(CommonJobOps, self).__init__()

    def formatTimeDelta(self, td):
        hours, remainder = divmod(td.seconds, 3600)
        minutes, seconds = divmod(remainder, 60)
        if td.days == 0:
            return '%i:%02i:%02i'%(hours, minutes, seconds)
        else:
            return '%i days, %i:%02i:%02i'%(td.days, hours, minutes, seconds)

    def substituteTimes(self):
        """
        The rc file is allowed to have character combinations such as <Y1> and <m2>, which mean,
        respectively, the starting year and the ending month. This routine goes through all the
        rc keys and makes the necessary substitutions.
        """
        match_string = []
        for atom in ['Y', 'y', 'm', 'M', 'd', 'H', 'b', 'B', 'j', 'p', 'S']:
            for i in range(1,3):
                rep_string = '<%1s%1i>'%(atom, i)
                match_string.append(rep_string)
        match_string = '|'.join(match_string)
        match_pattern = re.compile(match_string)
        for key in self.rcf.keys():
            value = self.rcf.get(key)
            if match_pattern.search(value):
                value = self.putDateString(value)
                self.rcf.replace(key, value)

    def putDateString(self, input_string, file=True):
        output_string = input_string
        for atom in ['Y', 'y', 'm', 'M', 'd', 'H', 'b', 'B', 'j', 'p', 'S']:
            for i, t in zip([1,2], [self.start_time, self.end_time]):
                rep_string = '<%1s%1i>'%(atom, i)
                form_string = '%%%1s'%atom
                output_string = output_string.replace(rep_string, t.strftime(form_string))
        return output_string

    def putTag(self, input_path, is_file=True):
        # add self.subdir_tag to input_path, which could be a file or a folder
        if is_file:
            dirname, filename = os.path.split(input_path)
            output_string = os.path.join(dirname, self.subdir_tag, filename)
        else:
            output_string = os.path.join(input_path, self.subdir_tag)
        return output_string

    def sendCompletionEmail(self, rc_file, start_time, end_time, dir_tag=None):
        # We will use python's smtplib to send an email to say that a job has finished successfully
        sender = self.emailSender()
        receivers = self.emailRecipient()
        server = self.SMTP_Server()

        if dir_tag is None or len(dir_tag) == 0:
            message_string = "The job chain with rc file \n %s \n between %s and %s, has finished successfully"%(
                rc_file, start_time.strftime("%Y-%m-%d %H:%M"), end_time.strftime("%Y-%m-%d %H:%M"))
        else:
            message_string = "The job chain with rc file \n %s \n and folder tag %s, between %s and %s, has finished successfully"%(
                rc_file, dir_tag, start_time.strftime("%Y-%m-%d %H:%M"), end_time.strftime("%Y-%m-%d %H:%M"))

        message = MIMEText(message_string)
        message['Subject'] = 'Job chain complete (%s)'%os.path.basename(rc_file)
        message['From'] = sender

        for receiver in receivers:
            message['To'] = receiver
            s = smtplib.SMTP(server)
            try:
                s.sendmail(sender, receiver, message.as_string())
            except:
                logging.error('Could not send completion email')
            s.quit()

    def sendErrorEmail(self, extra_msg, rc_file, start_time, end_time, dir_tag=None):
        sender = '%s@%s'%(os.environ['USER'], os.environ['HOSTNAME'])
        receivers = self.emailRecipient()
        server = self.SMTP_Server()

        message_string = extra_msg
        message_string += 'rc file: %s\n'%rc_file
        if dir_tag is not None and len(dir_tag) > 0:
            message_string += 'folder tag: %s\n'%dir_tag
        message_string += 'start date: %s\n'%start_time.strftime("%Y-%m-%d %H:%M")
        message_string += 'end date: %s\n'%end_time.strftime("%Y-%m-%d %H:%M")

        message = MIMEText(message_string)
        message['Subject'] = 'Var4D job chain interrupted (%s)'%os.path.basename(rc_file)
        message['From'] = sender

        for receiver in receivers:
            message['To'] = receiver
            s = smtplib.SMTP(server)
            try:
                s.sendmail(sender, receiver, message.as_string())
            except:
                logging.error('Could not send error email')
            s.quit()

    def shorten_filename(self, file_name, cut_segs):
        # Given a file name such as
        # /scratch2/portfolios/BMC/co2/Sourish.Basu/var4d-mt/radio_co2/glb3x2/ml60/tropo25/first_attempt/output/2006090200-2008030100/jobfile_fwd_000.jb
        # and cut_segs = 5, take out the first five parts of the filename
        all_parts = file_name.split(os.sep)
        all_parts = all_parts[cut_segs:]
        return os.sep.join(all_parts)

    def optim_state_file_name(self):
        optim_output_file = os.path.join(self.rcf.get('output.dir'), self.rcf.get('optimize.optimizedstate'))
        return optim_output_file

    def job_file(self, mode, iter):
        file_name = 'jobfile_%s_%03i.jb'%(mode, iter)
        return os.path.join(self.rcf.get('output.dir'), 'jb', file_name)

class LogFile(object):

    def __init__(self, *args, **kwargs):
        super(LogFile, self).__init__()

    def setLogFile(self, logfile_name):
        # Sometimes we want to set the name of a log file without going through the rc/start/end rigmarole
        logger = logging.getLogger()
        fileHandler = logging.FileHandler(logfile_name) # Could have used RotatingFileHandler, not necessary
        fileHandler.setLevel(logging.INFO)
        # In the basic LogRecord, there is no mapping for hostname, so we need a few lines of code.
        hostname = socket.gethostname()
        #format_string = '%%(asctime)s [%%(levelname)s] (%s) %%(filename)s:%%(lineno)s %%(message)s'%hostname
        #logformat = logging.Formatter(fmt=format_string, datefmt='%d %b %Y %H:%M')
        fileHandler.setFormatter(SpecialFormatter(hostname, datefmt='%d %b %Y %H:%M'))
        logger.addHandler(fileHandler)
        self.logfile_name = logfile_name
