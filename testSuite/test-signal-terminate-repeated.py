#!/usr/bin/env python3
"""Check that Galacticus exits promptly when a terminating signal is delivered twice.

GNU `timeout` sends ``SIGTERM`` both to the process it started and to that process's group, and `scancel` and a terminal's
Ctrl-C also signal the whole group, so Galacticus often receives the signal twice. The second copy may be delivered to a
different thread while the first is still being handled. Both handlers once went on to call `exit()` concurrently, which can
deadlock: with OpenBLAS, the first thread's exit-time library shutdown waited for an OpenBLAS thread which was itself
waiting to exit. The run then never ended, and needed ``SIGKILL``.

This starts `parameters/quickTest.xml` with several OpenMP threads in its own process group, sends ``SIGTERM`` to the process
and then to the group while the model is running, and checks that it exits promptly, with the status of the interrupt
handler, having entered that handler only once. This is repeated a few times, as which thread receives each signal is up to
the kernel. (Whether the deadlock itself can occur depends on the BLAS library which Galacticus is linked against.)

Andrew Benson, with assistance from Claude.
"""
import os
import signal
import subprocess
import sys
import time

import lxml.etree as etree

trialCount     =  5
delaySignal    =  1.0 # Time (in seconds) after starting the model at which to send the signals.
timeExitMaximum= 30.0 # Time (in seconds) after the signals within which the model must exit.
statusInterrupt=  2   # Exit status used by the interrupt handler (`Signal_Handler_SIGINT` in `source/error/_module.F90`).
countLinesLog  = 30   # Number of lines from the end of a failed trial's model log to show.

def reportLog(logFileName):
    """Show the end of a failed trial's model log, as CI keeps only this script's output. Each line is indented, so that no
    line of the log can be mistaken for a marker line of this test."""
    with open(logFileName, errors="replace") as logFile:
        lines = logFile.read().splitlines()
    print(f"  last {min(len(lines),countLinesLog)} of {len(lines)} lines of {logFileName}:")
    for line in lines[-countLinesLog:]:
        print(f"  | {line}")

# Make a copy of the quickTest model which writes its output to the test suite outputs directory.
os.makedirs("outputs", exist_ok=True)
outputFileName = os.path.abspath(os.path.join("outputs", "signalTerminateRepeated.hdf5"))
parameterFileName = os.path.abspath(os.path.join("outputs", "signalTerminateRepeated.xml"))
tree = etree.parse("../parameters/quickTest.xml")
root = tree.getroot()
for element in root.findall("outputFileName"):
    root.remove(element)
etree.SubElement(root, "outputFileName", value=outputFileName)
tree.write(parameterFileName)

environment = dict(os.environ, OMP_NUM_THREADS="4")
for trial in range(trialCount):
    logFileName = os.path.join("outputs", f"signalTerminateRepeated{trial}.log")
    with open(logFileName, "w") as logFile:
        process = subprocess.Popen(["./Galacticus.exe", parameterFileName], cwd="..", stdout=logFile, stderr=subprocess.STDOUT,
                                   env=environment, start_new_session=True)
        time.sleep(delaySignal)
        if process.poll() is not None:
            print(f"FAILED: trial {trial}: the model ended (status {process.returncode}) before it could be signaled, so nothing was tested")
            reportLog(logFileName)
            continue
        timeSignal = time.time()
        os.kill(process.pid, signal.SIGTERM)
        os.killpg(process.pid, signal.SIGTERM)
        try:
            status = process.wait(timeout=timeExitMaximum)
        except subprocess.TimeoutExpired:
            os.killpg(process.pid, signal.SIGKILL)
            process.wait()
            print(f"FAILED: trial {trial}: the model had not exited {timeExitMaximum:.0f}s after being sent SIGTERM twice")
            reportLog(logFileName)
            continue
        timeExit = time.time()-timeSignal
    with open(logFileName) as logFile:
        countEntries = logFile.read().count("Galacticus was interrupted")
    if status != statusInterrupt:
        print(f"FAILED: trial {trial}: the model exited with status {status}, not the interrupt handler's status {statusInterrupt}")
        reportLog(logFileName)
    elif countEntries != 1:
        print(f"FAILED: trial {trial}: the interrupt handler was entered {countEntries} times, not once")
        reportLog(logFileName)
    else:
        print(f"SUCCESS: trial {trial}: the model exited {timeExit:.1f}s after being sent SIGTERM twice, having entered the interrupt handler once")
if os.path.exists(outputFileName):
    os.remove(outputFileName)
sys.exit(0)
