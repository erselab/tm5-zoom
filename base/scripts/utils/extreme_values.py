#!/usr/bin/env python

from netCDF4 import Dataset
from argparse import ArgumentParser, HelpFormatter
import numpy, os, sys
from Queue import Queue, Empty

message_q = Queue()

def traverseGroup(gid, group_path, optn):
    """
    Given a netcdf group ID, which can also be the root group, print the maximum and minimum
    value for all the variables in the group, and then call traverseGroup on all subgroups.
    """
    # Now the variables, but only if they exist in both groups
    for var_name, var_obj in gid.variables.items():
        try:
            message_q.put("%s : %s"%(os.path.join(group_path, var_name), optn(var_obj[:])))
        except TypeError:
            message_q.put("%s : %s"%(os.path.join(group_path, var_name), '----'))
    if len(gid.variables.keys()) > 0:
        message_q.put('')
    # Now call self on subgroups
    for group_name, group_id in gid.groups.items():
        traverseGroup(group_id, os.path.join(group_path, group_name), optn)

def printSyntax():
    """
    Print the syntax of this command, subtract_files.py
    """
    print
    print 'Usage: extreme_values.py <option> file file ...'
    print
    print 'For each variable in the given netcdf file, print its maximum, minimum, peak to peak,'
    print 'or maximum of absolute values. <option> can be one of --min, --max, --ptp or --absmax.'
    print 'There is no default, so you must specify one.'
    print

def printQ():
    # get the maximum variable name length
    new_array = []
    max_len = 0
    while True:
        try:
            s = message_q.get(False)
            new_array.append(s)
            if len(s) > 0:
                var_name = ':'.join(s.split(':')[:-1]).strip()
                max_len = max(max_len, len(var_name))
        except Empty:
            break
    for line in new_array:
        if len(line) > 0:
            var = ':'.join(line.split(':')[:-1]).strip()
            value = line.split(':')[-1].strip()
            print "%s : %s"%(var.ljust(max_len), value)
        else:
            print '-'*max_len

if __name__ == '__main__':

    parser = ArgumentParser(usage='%(prog)s <options> operation netcdf_files', formatter_class=lambda prog: HelpFormatter(prog,max_help_position=30,width=130))

    parser.add_argument(
        '--max-elems',
        dest='max_elems',
        type=int,
        default=5,
        help='When printing unique values, do not print anything if number of unique values is more than max_elems',
        )

    parser.add_argument(
        'operation',
        choices=['min', 'max', 'ptp', 'avg', 'isnan', 'isinf', 'absmax', 'absmin', 'median', 'unique'],
        help='Choose one operation to perform on each of the variables in the netcdf file',
        )

    parser.add_argument(
        'netcdf_files',
        nargs='+',
        help='Netcdf file(s) to process',
        )

    args = parser.parse_args()

    if args.operation == 'unique':
        optn = lambda x: numpy.unique(x) if len(numpy.unique(x)) <= args.max_elems else 'More than %d unique values'%args.max_elems
        optn_string = 'Unique values'

    elif args.operation == 'min':
        optn = numpy.min
        optn_string = "Minimum"

    elif args.operation == 'avg':
        optn = numpy.average
        optn_string = "Average"

    elif args.operation == 'max':
        optn = numpy.max
        optn_string = "Maximum"

    elif args.operation == 'ptp':
        optn = numpy.ptp
        optn_string = "Peak to peak"

    elif args.operation == 'absmax':
        optn = lambda x: numpy.max(numpy.abs(x))
        optn_string = "Maximum of absolute"

    elif args.operation == 'absmin':
        optn = lambda x: numpy.min(numpy.abs(x))
        optn_string = "Minimum of absolute"

    elif args.operation == 'median':
        optn = lambda x: numpy.percentile(x, 50.0)
        optn_string = "Median"

    elif args.operation == 'isnan':
        optn = lambda x: numpy.any(numpy.isnan(x))
        optn_string = "NaN"

    elif args.operation == 'isinf':
        optn = lambda x: numpy.any(numpy.isinf(x))
        optn_string = "Inf"

    for file_name in args.netcdf_files:
        print "======== %s values for %s ========"%(optn_string, file_name)
        with Dataset(file_name, 'r') as fid:
            traverseGroup(fid, '/', optn)
        printQ()
