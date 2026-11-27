#!/bin/sh

# Wrapper script called by Make when generating timing and memory profile reports of builds.
# Andrew Benson (21-June-2021)

shift  # get rid of the '-c' supplied by make.

# Determine whether GNU `time` is available. The presence of an executable `/usr/bin/time` is not
# sufficient: on some systems (e.g. macOS) this is BSD `time`, which does not support the `-f` and
# `-o` options used below. We therefore probe explicitly for support of the GNU syntax.
gnuTime=
if [ -x /usr/bin/time ] && /usr/bin/time -f '%M' -o /dev/null true >/dev/null 2>&1; then
    gnuTime=/usr/bin/time
fi

# Ensure the temporary file (if any) is removed when the script exits, including if the task is
# interrupted by a signal.
memFile=
trap 'test -n "$memFile" && rm -f "$memFile"'           EXIT
trap 'test -n "$memFile" && rm -f "$memFile"; exit 1'   HUP INT TERM

# Print the current time, in RFC 3339 form with a space separating date and time. Microsecond
# resolution is used where `date` supports it (`%N`), since many build tasks take well under a
# second; otherwise whole seconds are reported. Both forms are accepted by `buildProfiler.py`.
# The nanoseconds are asked for in full (`%N`) and cut to microseconds here, rather than with
# `%6N`: the `date` of uutils coreutils (the default in recent Ubuntu releases) drops the leading
# zeros of `%6N` (so 0.001467 s is printed as .146738), putting some stop times before their
# start times. The cut is made by parameter expansion, so that no further process is started.
timeStamp() {
    stamp=`date '+%Y-%m-%d %H:%M:%S.%N%:z' 2>/dev/null`
    case "$stamp" in
        *.[0-9][0-9][0-9][0-9][0-9][0-9][0-9][0-9][0-9][+-][0-9][0-9]:[0-9][0-9])
            zone=${stamp#"${stamp%??????}"}
            stamp=${stamp%??????}
            echo "${stamp%???}$zone" ;;
        *) date --rfc-3339=seconds ;;
    esac
}

# Capture the start time, run the supplied command, and capture the stop time. Where possible the
# peak memory usage of the command is also measured.
start=`timeStamp`
# Peak resident set size of the task, in kilobytes. A value of -1 indicates that memory usage could
# not be measured (for example, because GNU `time` is unavailable).
maxRSS=-1
if [ -n "$gnuTime" ] && memFile=`mktemp 2>/dev/null`; then
    # Use GNU `time` to measure the peak resident set size of the task, writing the result to the
    # temporary file so that it is not mixed into the build log. GNU `time` exits with the wrapped
    # command's exit status, so capturing it here preserves the recipe's status.
    "$gnuTime" -f '%M' -o "$memFile" sh -c "$@"
    status=$?
    # GNU `time` precedes the measurement with a line "Command exited with non-zero status N" when
    # the command fails, so the last line is read.
    if [ -s "$memFile" ]; then
        maxRSS=`tail -n 1 "$memFile"`
    fi
    # Guard against any non-numeric output (e.g. an error message from `time`).
    case "$maxRSS" in
        ''|*[!0-9]*) maxRSS=-1 ;;
    esac
else
    # GNU `time` is unavailable (or a temporary file could not be created), so run the command
    # without measuring memory usage.
    memFile=
    eval "$@"
    status=$?
fi
stop=`timeStamp`

# Write our report, on a single line: a recipe line continued (with `\`) over several lines is
# passed to the shell with its newlines, so these are joined (dropping the continuation
# backslashes), so that a reader of the log sees the whole command in its task record. `printf`
# is used, not `echo`, since some shells' `echo` would expand escape sequences (e.g. `\n`) in it.
command="$*"
case "$command" in
    *"
"*) command=$(printf '%s\n' "$command" | awk 'BEGIN {ORS=""} {sub(/[ \t]*\\$/, ""); if (NR > 1) print " "; print}') ;;
esac
printf "++Task: {%s|%s|%s} '%s'\n" "$start" "$stop" "$maxRSS" "$command"

# Propagate the wrapped command's exit status. This script is used as make's SHELL, so exiting 0
# unconditionally would make every recipe appear to succeed — make would be unable to detect any
# failed compile or link during a profiled ('compileprof') build.
exit $status
