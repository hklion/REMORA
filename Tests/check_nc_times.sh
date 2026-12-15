#!/bin/sh
#
# Check the ocean_time records of NetCDF history files against expected values.
#
# usage: check_nc_times.sh <ncmpidump_exe> <file>=<t1>,<t2>,... [<file>=<t1>,... ...]
#
# Used by add_test_nc_times in CTestList.cmake. Each file must exist and hold exactly the
# listed times, in order, as ncmpidump prints them. Every mismatch is reported before exiting.

ncmpidump=$1
shift

status=0
for spec in "$@"; do
    file=${spec%%=*}
    expected=${spec#*=}
    if [ ! -f "$file" ]; then
        echo "MISSING: $file"
        status=1
        continue
    fi
    # The data section prints "ocean_time = 0, 30 ;", possibly over several lines
    got=$("$ncmpidump" -v ocean_time "$file" | sed -n '/^data:/,$p' | tr -d '\n' |
          sed 's/.*ocean_time = //; s/ *;.*//; s/ //g')
    if [ "$got" = "$expected" ]; then
        echo "OK: $file holds ocean_time $got"
    else
        echo "MISMATCH: $file holds ocean_time $got, expected $expected"
        status=1
    fi
done
exit $status
