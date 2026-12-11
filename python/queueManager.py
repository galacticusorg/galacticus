"""Provides functionality to manage jobs in queue managers (e.g. SLURM).

Andrew Benson (25-February-2025)
"""
import os
import time
import re
import json
import lxml.etree as ET
import subprocess

__all__ = ['QueueManager', 'SLURMManager', 'factory', 'translate_job', 'submit_jobs',
           'submit_job_detached']

# Mapping of job-dict keys to SLURM `#SBATCH` option names.
_SLURM_OPTION_MAP = {
    "label":           "job-name"       ,
    "partition":       "partition"      ,
    "nice":            "nice"           ,
    "nodes":           "nodes"          ,
    "tasksPerNode":    "ntasks-per-node",
    "cpusPerTask":     "cpus-per-task"  ,
    "memoryPerThread": "mem-per-cpu"    ,
    "memory":          "mem"            ,
    "walltime":        "time"           ,
    "logOutput":       "output"         ,
    "logError":        "error"          ,
    "array":           "array"
}


class QueueManager:
    """Base class for queue managers"""
    def __init__(self,name):
        self.name = name

def factory(args):
    """A simple factory to return a queue manager appropriate for the current system."""
    if not os.path.exists(os.environ['GALACTICUS_EXEC_PATH']+"/galacticusConfig.xml"):
        raise Exception("unable to locate the `galacticusConfig.xml` file")
    config      = ET.parse(os.environ['GALACTICUS_EXEC_PATH']+"/galacticusConfig.xml")
    hosts       = config.findall('.//queueManager/host')
    managerType = None
    for host in hosts:
        name = host.find('name')
        if name is None or name.text is None:
            raise ValueError("malformed galacticusConfig.xml: queueManager/host is missing a non-empty <name>")
        match = re.search(name.text,os.environ['HOSTNAME'])
        if match:
            manager = host.find('manager')
            if manager is None or manager.text is None:
                raise ValueError(f"malformed galacticusConfig.xml: queueManager/host '{name.text}' is missing a non-empty <manager>")
            managerType = manager.text
    if managerType is None:
        raise Exception(f"No manager defined for this system")
    hosts = config.findall('.//'+managerType+'/host')
    hostConfig = None
    for host in hosts:
        name = host.find('name')
        if name is None or name.text is None:
            raise ValueError(f"malformed galacticusConfig.xml: {managerType}/host is missing a non-empty <name>")
        match = re.search(name.text,os.environ['HOSTNAME'])
        if match:
            hostConfig = host
    if hostConfig is None:
        raise Exception(f"No config found for manager on this system")
    if managerType == "slurm":
        return SLURMManager(hostConfig,args)
    else:
        raise Exception(f"Unknown queue manager type '{managerType}'")
        
class SLURMManager(QueueManager):
    """A queue manager that interfaces with SLURM."""
    def __init__(self,config,args):
        super().__init__("SLURM")
        # Defaults for options which are always used, so that a `galacticusConfig.xml`
        # host block which omits them (or a caller which passes `None`) does not cause
        # a `KeyError` part way through submission. `partition` has no default - it is
        # genuinely optional, and omitting it selects the cluster default partition.
        self.options = {
            'jobMaximum'  : 10,
            'waitOnSubmit': 10,
            'waitOnActive': 60
        }
        for option in 'partition',:
            optionElement = config.find(option)
            if optionElement is not None:
                self.options[option]  = config.find(option).text
        # `nice` (lower the priority of submitted jobs by this amount) is optional; with no
        # value the jobs get SLURM's default of 0. Only non-negative values are allowed, as
        # raising priority (negative nice) requires SLURM operator privileges.
        optionElement = config.find('nice')
        if optionElement is not None and optionElement.text is not None:
            self.options['nice'] = int(optionElement.text)
        for option in 'jobMaximum', 'waitOnSubmit', 'waitOnActive':
            optionElement = config.find(option)
            if optionElement is not None:
                self.options[option]  = int(config.find(option).text)
        if 'partition'    in vars(args) and args.partition    is not None:
            self.options['partition'   ] = args.partition
        if 'nice'         in vars(args) and args.nice         is not None:
            self.options['nice'        ] = args.nice
        if 'nice' in self.options and self.options['nice'] < 0:
            raise ValueError(f"`nice` must be non-negative (got {self.options['nice']}): a negative value requires SLURM operator privileges")
        if 'jobMaximum'   in vars(args) and args.jobMaximum   is not None:
            self.options['jobMaximum'  ] = args.jobMaximum
        if 'waitOnSubmit' in vars(args) and args.waitOnSubmit is not None:
            self.options['waitOnSubmit'] = args.waitOnSubmit
        if 'waitOnActive' in vars(args) and args.waitOnActive is not None:
            self.options['waitOnActive'] = args.waitOnActive
        # A `jobMaximum` below one would stop jobs submitted one at a time from ever being submitted.
        if self.options['jobMaximum'] < 1:
            raise ValueError(f"`jobMaximum` must be at least 1 (got {self.options['jobMaximum']}) - it limits the jobs submitted one at a time; use `arrayTaskMaximum` to limit the tasks of an array job")
        # The limit on the tasks of an array job running at once. This is set separately from `jobMaximum` (which limits jobs
        # submitted one at a time), and there is no limit unless it is set. Zero also means no limit.
        self.arrayTaskMaximum = None
        optionElement = config.find('arrayTaskMaximum')
        if optionElement is not None:
            self.arrayTaskMaximum = int(optionElement.text)
        if vars(args).get('arrayTaskMaximum') is not None:
            self.arrayTaskMaximum = args.arrayTaskMaximum
        if self.arrayTaskMaximum is not None and self.arrayTaskMaximum < 0:
            raise ValueError(f"`arrayTaskMaximum` must not be negative (got {self.arrayTaskMaximum})")
        if self.arrayTaskMaximum == 0:
            self.arrayTaskMaximum = None

    def _submitOne(self,job):
        """Prepare a job (defaults, task/memory sizing, launch file) and `sbatch` it.

        Sets ``job['jobID']`` and ``job['state']`` and returns the job ID. Does not
        wait for or monitor the job. Shared by the blocking ``submitJobs`` and the
        non-blocking ``submit_detached``.
        """
        # Set job defaults.
        if "partition" not in job and "partition" in self.options:
            job['partition'] = self.options['partition']
        if "nice" not in job and "nice" in self.options:
            job['nice'] = self.options['nice']
        # Determine number of tasks such that we do not exceed the available memory.
        if "memoryPerThread" in job and not "tasksPerNode" in job:
            optimizeFor    = job['optimizeFor'] if "optimizeFor" in job else "threads"
            useMemory      = "maximum" if optimizeFor == "threads" else "minimum"
            memoryFraction = 0.8
            command        = [ 'sinfo' ]
            if "partition" in job:
                command.extend(['--partition', job['partition']])
            command.append('--json')
            sinfo = subprocess.run(command, capture_output=True, text=True)
            if sinfo.returncode != 0:
                raise Exception("`sinfo` failed")
            partitionData       = json.loads(sinfo.stdout)
            job['tasksPerNode'] = 0 if useMemory == "maximum" else 1000000
            job['cpusPerTask' ] = 1
            for node in partitionData['sinfo']:
                countCPUsLimit = min(node['cpus']['maximum'],int(memoryFraction*node['memory'][useMemory]/job['memoryPerThread']))
                if useMemory == "maximum":
                    if countCPUsLimit > job['tasksPerNode']:
                        job['tasksPerNode'] = countCPUsLimit
                else:
                    if countCPUsLimit < job['tasksPerNode']:
                        job['tasksPerNode'] = countCPUsLimit
        # Create the job submit file.
        with open(job['launchFile'],"w") as fileBatch:
            fileBatch.write('#!/bin/bash\n')
            for option in job:
                if option in _SLURM_OPTION_MAP:
                    suffix = "M" if re.match(r"^mem\-",_SLURM_OPTION_MAP[option],) else ""
                    fileBatch.write(f'#SBATCH --{_SLURM_OPTION_MAP[option]}={job[option]}{suffix}\n')
            fileBatch.write(f'ulimit -t unlimited\n')
            fileBatch.write(f'ulimit -c unlimited\n')
            if "countOpenMPThreads" in job:
                fileBatch.write(f'export OMP_NUM_THREADS={job["countOpenMPThreads"]}\n')
            fileBatch.write(f'{job["command"]}\n')
            fileBatch.write(f'exit\n')
        print(f'Submitting job "{job["label"]}"')
        countSubmitAttempts = 0
        submitSuccess       = False
        while not submitSuccess and countSubmitAttempts < 10:
            sbatch = subprocess.run(['sbatch', job['launchFile']], capture_output=True, text=True)
            if sbatch.returncode == 0:
                submitSuccess = True
                # Extract the job ID.
                match = re.search(r"\d+", sbatch.stdout)
                if match:
                    job['jobID'] = match.group(0)
                    job['state'] = "PENDING"
                else:
                    raise Exception(f"`sbatch` command did not return job ID")
            else:
                countSubmitAttempts += 1
                print(f"`sbatch` command failed with return code: {sbatch.returncode}")
                print(sbatch.stderr)
                timeSleep = max([1,self.options['waitOnSubmit']])*2**countSubmitAttempts
                print(f"waiting {timeSleep} s to try again....")
                time.sleep(timeSleep)
        if not submitSuccess:
            raise Exception("`sbatch` command failed after multiple attempts")
        return job['jobID']

    def submit_detached(self,job):
        """Prepare and submit a single job, returning its job ID, without waiting."""
        return self._submitOne(job)

    # The maximum time (in seconds) to spend submitting jobs before polling again.
    timeSubmitMaximum = 300.0

    def _activeJobStates(self):
        """Return a dictionary of the states of this user's active (running or pending) jobs, keyed by job ID, or `None` if
        `squeue` fails.

        Plain-text output is used rather than `--json`: the JSON record of each job is about 20 kB, so with many thousands of
        jobs queued every poll would otherwise parse hundreds of megabytes.
        """
        activeStates = [ "RUNNING", "PENDING" ]
        squeue       = subprocess.run(['squeue', '--me', '--noheader', '--format=%i %T'], capture_output=True, text=True)
        if squeue.returncode != 0:
            print(f"`squeue` command failed with return code: {squeue.returncode}", flush=True)
            print(squeue.stderr, flush=True)
            return None
        states = {}
        for line in squeue.stdout.splitlines():
            columns = line.split()
            if len(columns) != 2 or columns[1] not in activeStates:
                continue
            states[columns[0]] = columns[1]
        return states

    def _exitStatuses(self,jobIDs):
        """Return a dictionary of the return codes of the given (finished) jobs, keyed by job ID, or `None` if `sacct` fails.
        Jobs for which `sacct` has no record are absent from the dictionary.

        Never call `sacct` with an empty job list: `sacct -j ''` reports every job run by this user since midnight. Queries are
        made in chunks to keep the command line short.
        """
        statuses   = {}
        jobIDs     = list(jobIDs)
        countChunk = 500
        for i in range(0,len(jobIDs),countChunk):
            sacct = subprocess.run(['sacct', '--allocations', '--noheader', '--parsable2', '--format=JobID,ExitCode', '-j', ",".join(jobIDs[i:i+countChunk])], capture_output=True, text=True)
            if sacct.returncode != 0:
                print(f"`sacct` command failed with return code: {sacct.returncode}", flush=True)
                print(sacct.stderr, flush=True)
                return None
            for line in sacct.stdout.splitlines():
                columns = line.split("|")
                if len(columns) != 2:
                    continue
                # The exit code is reported as "returnCode:signal".
                try:
                    statuses[columns[0]] = int(columns[1].split(":")[0])
                except ValueError:
                    statuses[columns[0]] = -2
        return statuses

    def submitJobs(self,jobs):
        """Submit jobs to a SLURM queue manager and wait for completion."""
        # Iterate until all jobs are finished.
        activeJobs   = {}
        timeReport   = time.time()
        while len(activeJobs) > 0 or len(jobs) > 0:
            timePoll    = time.time()
            # Find all running jobs for this user.
            runningJobs = self._activeJobStates()
            if runningJobs is None:
                # `squeue` failed - do not exit as this could be a temporary failure.
                time.sleep(self.options['waitOnActive'])
                continue
            for jobID in runningJobs:
                if jobID not in activeJobs:
                    continue
                if runningJobs[jobID] == "RUNNING" and activeJobs[jobID]['state'] != "RUNNING":
                    print(f'Job "{activeJobs[jobID]["label"]}" has started')
                activeJobs[jobID]['state'] = runningJobs[jobID]
            # Find jobs that are no longer active, and get their status.
            jobIDsFinished = [jobID for jobID in activeJobs if jobID not in runningJobs]
            countCompleted = 0
            if len(jobIDsFinished) > 0:
                exitStatuses = self._exitStatuses(jobIDsFinished)
                if exitStatuses is None:
                    # `sacct` failed - do not exit as this could be a temporary failure.
                    time.sleep(self.options['waitOnActive'])
                    continue
                for jobID in jobIDsFinished:
                    if jobID in exitStatuses:
                        print(f'Job "{activeJobs[jobID]["label"]}" has finished')
                        activeJobs[jobID]['exitStatus'] = exitStatuses[jobID]
                        # Perform any "on completion" task.
                        if 'onCompletion' in activeJobs[jobID]:
                            activeJobs[jobID]['onCompletion'](activeJobs[jobID])
                        # Remove the job from the list of active jobs.
                        del activeJobs[jobID]
                        countCompleted += 1
                    else:
                        # No data from `sacct` (its database may lag behind the controller) - check again on the next poll.
                        activeJobs[jobID]['exitStatus'] = -1
            # Decide if we should submit new jobs.
            didSubmit       = False
            countNewSubmits = self.options['jobMaximum']-len(runningJobs)
            while countNewSubmits > 0 and len(jobs) > 0:
                # Return to polling after a limited time. Each `sbatch` can take several seconds, so filling thousands of free
                # slots in one pass would otherwise delay the processing of completed jobs for hours.
                if didSubmit and time.time()-timePoll > self.timeSubmitMaximum:
                    break
                # Get the next job.
                job = jobs.pop()
                # Prepare and submit it (writes the launch file, sbatch, sets jobID).
                self._submitOne(job)
                activeJobs[job['jobID']] = job
                # Record that we submitted a job.
                didSubmit = True
                # Decrement the number of new jobs we can submit.
                countNewSubmits = countNewSubmits-1
                # Wait before submitting a new job.
                time.sleep(self.options['waitOnSubmit'])
            # Report progress periodically, so that a stalled manager can be distinguished from a slow queue.
            if time.time()-timeReport > 600.0:
                print(f"Queue manager: {len(activeJobs)} active jobs, {len(jobs)} waiting to be submitted; last poll took {time.time()-timePoll:.1f} s and completed {countCompleted} jobs", flush=True)
                timeReport = time.time()
            # If no jobs were submitted, wait before checking again.
            if not didSubmit:
                time.sleep(self.options['waitOnActive'])

def translate_job(job):
    """Translate legacy-style job dict keys to queueManager keys."""
    j = dict(job)
    if 'ompThreads' in j:
        j['countOpenMPThreads'] = j.pop('ompThreads')
    if 'mem' in j:
        j['memory'] = j.pop('mem')
    if 'logFile' in j:
        log = j.pop('logFile')
        j.setdefault('logOutput', log)
        j.setdefault('logError',  log)
    if 'ppn' in j:
        j['tasksPerNode'] = j.pop('ppn')
    return j


def submit_jobs(manager, jobs):
    """Submit a list of legacy-style job dicts via the queue manager."""
    if jobs:
        manager.submitJobs([translate_job(j) for j in jobs])


def submit_job_detached(manager, job):
    """Submit a single Perl-style job dict without waiting; return its job ID.

    Unlike :func:`submit_jobs`, this does not poll for or wait on completion — it
    writes the launch file, `sbatch`\\es the job, and returns immediately. Intended
    for a detached driver that submits, records the job ID, and exits.
    """
    return manager.submit_detached(translate_job(job))
