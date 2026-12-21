"""Step 4 of the workflow: Slurm job scripts for running NAME on LOTUS2 (JASMIN).

Where this sits (see docs/workflow.md)
--------------------------------------
    3. write NAME input  ->  **4. run NAME on LOTUS2**  ->  5. read NAME output

The environment (modules, OpenMP variables, shumlib library path) is the one used by the NAME
team's 8.7.1 demo scripts; see docs/jasmin.md.

Threads: NAME will not use more threads than OpenMP reports as available
(``OMP_NUM_THREADS``), and LOTUS2 only gives a job the CPUs it asks for
(``--cpus-per-task``). So the job's CPUs, ``OMP_NUM_THREADS`` and the input file's ``Threads``
must all be the same number; here they all come from ``RunSettings.threads``.

Files: ``write_job_script`` writes a NAME job (``prepare`` writes ``<day folder>/job.sbatch`` and
``<day folder>/surface_pressure/job.sbatch``); ``write_met_restore_job`` writes the month's
``restore_met.sbatch``. Submit them with the month's ``submit.sh``, not one by one (the order
matters). A NAME job runs in its folder, logs to ``slurm-<jobid>.out/.err`` there (NAME's own
screen output, the exit code and the run time are in ``.out``), and exits non-zero if NAME's
exit code is non-zero or NAME's error file (``<input stem>Error.txt``, e.g. ``inputError.txt``)
is not empty, so the jobs that depend on it do not start. Check a failed day with ``squeue`` /
``sacct`` and those files.
"""

import subprocess
from pathlib import Path

from name_satellite.met import NAME_DIR, NAME_GWS

# Maximum CPUs per job for each LOTUS2 QoS (help.jasmin.ac.uk, checked 2026-11-09), and the
# partition each QoS belongs to.
QOS_LIMITS = {
    "debug": {"partition": "debug", "max_cpus": 8},
    "short": {"partition": "standard", "max_cpus": 1},
    "standard": {"partition": "standard", "max_cpus": 1},
    "long": {"partition": "standard", "max_cpus": 1},
    "high": {"partition": "standard", "max_cpus": 96},
}

SHUMLIB = NAME_GWS / "lib" / "shumlib_2024.11.1" / "jasmin-lotus-ifx-gcc" / "lib"

JOB_TEMPLATE = """\
#!/bin/bash
#SBATCH --job-name={job_name}
#SBATCH --account={account}
#SBATCH --partition={partition}
#SBATCH --qos={qos}
#SBATCH --time={time}
#SBATCH --mem={memory}
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task={threads}
#SBATCH --hint=compute_bound
#SBATCH --output={work}/slurm-%j.out
#SBATCH --error={work}/slurm-%j.err

# NAME 8.7.1 environment, as in the NAME team's demo scripts (docs/jasmin.md)
module load jaspy
module load oneapi/compilers/24.2.0
module load oneapi/mpi/24.2.0
module load netcdf/intel2024.2.0/4.9.2
module load netcdf/intel2024.2.0/fortran/4.6.1
export OMP_NUM_THREADS={threads}  # must equal --cpus-per-task and the input file's Threads
export OMP_PROC_BIND=close
export OMP_STACKSIZE='32m'
export LD_LIBRARY_PATH=${{LD_LIBRARY_PATH}}:{shumlib}  # needed to read UM met files
{before_name}
cd {work}
echo "Started $(date) on $(hostname) with {threads} thread(s)"
time mpirun -np 1 {name_dir}/Executables_Linux/nameiii_64bit_par.exe {input_file}
status=$?
echo "NAME exit code $status; finished $(date)"
# NAME can exit 0 although it reported errors (e.g. lost particles): judge the run by its error
# file too (docs/jasmin.md). A non-zero exit makes dependent jobs (afterok) not start.
error_file={error_file}
if [ -s "$error_file" ]; then
    echo "Error file $error_file is not empty:"; cat "$error_file"
    [ $status -eq 0 ] && status=1
fi
exit $status
"""

# Restoring (copying and unzipping) the met a run needs from the NAME met archive, as its own job:
# NAME jobs must not restore into a shared met folder at the same time (dev/notes, benchmark).
MET_RESTORE_TEMPLATE = """\
#!/bin/bash
#SBATCH --job-name={job_name}
#SBATCH --account={account}
#SBATCH --partition=standard
#SBATCH --qos=standard
#SBATCH --time={time}
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1
#SBATCH --output={work}/restore-%j.out
#SBATCH --error={work}/restore-%j.err

set -e
cd {repo}
{commands}
"""

MET_RESTORE_COMMAND = """\
time ~/.local/bin/uv run --no-sync python -m name_satellite.met_restore \\
    {version} {start} {end} {folder}"""

REPO = Path(__file__).resolve().parents[2]


def write_job_script(
    path,
    work_dir,
    input_file,
    threads,
    qos="debug",
    time="00:30:00",
    memory="16G",
    job_name="name_satellite",
    account="acrg",
    before_name="",
    name_dir=NAME_DIR,
):
    """Write a Slurm job script that runs NAME 8.7.1 on one input file.

    Args:
        path: job script to write.
        work_dir: folder the job runs in (Slurm logs go here).
        input_file: NAME input file (written with the same number of threads).
        threads: OpenMP threads = CPUs requested.
        qos: LOTUS2 QoS; the partition follows from it. Must allow ``threads`` CPUs.
        time, memory: Slurm limits, e.g. "02:00:00", "16G".
        account: Slurm account (decision D15: acrg).
        before_name: shell lines to run before NAME (e.g. writing the input file,
            ``prepare.write_main_input``); the job stops with an error if they fail.
        name_dir: NAME installation whose executable runs (default the NAME team's 8.7.1;
            ``met.PATCHED_NAME_DIR`` for the patched fate records, X20).

    Returns:
        The path written.

    Raises:
        ValueError for an unknown QoS, or more threads than the QoS allows.
    """
    if qos not in QOS_LIMITS:
        raise ValueError(f"Unknown QoS {qos!r}; choose from {sorted(QOS_LIMITS)}")
    if not 1 <= threads <= QOS_LIMITS[qos]["max_cpus"]:
        raise ValueError(
            f"QoS {qos!r} allows at most {QOS_LIMITS[qos]['max_cpus']} CPU(s); asked for {threads}"
        )
    text = JOB_TEMPLATE.format(
        job_name=job_name,
        account=account,
        partition=QOS_LIMITS[qos]["partition"],
        qos=qos,
        time=time,
        memory=memory,
        threads=threads,
        work=work_dir,
        shumlib=SHUMLIB,
        name_dir=name_dir,
        input_file=input_file,
        before_name=f"\n{before_name.rstrip()}\n" if before_name else "",
        # NAME names its error file after the input file: input.txt -> inputError.txt
        error_file=Path(work_dir) / (Path(input_file).stem + "Error.txt"),
    )
    path = Path(path)
    path.write_text(text)
    return path


def write_met_restore_job(
    path,
    work_dir,
    met_version_name,
    start,
    end,
    met_folder,
    time="08:00:00",
    account="acrg",
    periods=None,
):
    """Write a Slurm job that restores the met for a period (or several) into a met folder.

    Args:
        path: job script to write.
        work_dir: folder for the job's logs.
        met_version_name: e.g. "UMG_Mk6PT" (``met.MET_VERSIONS``).
        start, end: period of met needed (ISO strings, e.g. "2012-12-02T14:58"); ignored if
            ``periods`` is given.
        met_folder: where the met files go (shared by the runs that use it).
        time: Slurm time limit.
        account: Slurm account (D15).
        periods: optional list of (start, end) periods, restored one after another; for runs
            whose met periods leave gaps (e.g. around missing met, D35), so the gaps are not
            asked for.

    Returns:
        The path written.
    """
    if periods is None:
        periods = [(start, end)]
    commands = "\n".join(
        MET_RESTORE_COMMAND.format(
            version=met_version_name, start=period_start, end=period_end, folder=met_folder
        )
        for period_start, period_end in periods
    )
    text = MET_RESTORE_TEMPLATE.format(
        job_name=f"restore_{met_version_name}",
        account=account,
        time=time,
        work=work_dir,
        repo=REPO,
        commands=commands,
    )
    path = Path(path)
    path.write_text(text)
    return path


def slurm_usage(job_ids):
    """Wall time, CPUs, node and peak memory of finished Slurm jobs (``sacct``), for run records.

    Args:
        job_ids: Slurm job IDs.

    Returns:
        A list of dicts, one per job: ``job``, ``name``, ``elapsed`` (Slurm's text, e.g.
        "02:54:10"), ``cpus``, ``node``, ``state`` and ``max_rss`` (the largest MaxRSS of the job's
        steps, Slurm's text, e.g. "20.6G"; NAME's memory is in its step, not the job line).
    """
    out = subprocess.run(
        [
            "sacct", "-n", "-P", "-j", ",".join(str(j) for j in job_ids),
            "-o", "JobID,JobName,Elapsed,AllocCPUS,NodeList,MaxRSS,State",
        ],
        capture_output=True, text=True, check=True,
    ).stdout  # fmt: skip
    rows = {}
    peak = {}
    for line in out.splitlines():
        job, name, elapsed, cpus, node, rss, state = line.split("|")
        if "." in job:  # a job step (.batch, .extern, .0): NAME's memory is in its step
            if rss:
                peak[job.split(".")[0]] = max(peak.get(job.split(".")[0], ""), rss, key=_kilobytes)
            continue
        rows[job] = {"job": job, "name": name, "elapsed": elapsed, "cpus": cpus, "node": node,
                     "state": state}  # fmt: skip
    for job, row in rows.items():
        row["max_rss"] = peak.get(job, "")
    return list(rows.values())


def _kilobytes(rss):
    """Slurm's MaxRSS text (e.g. "5023852K", "18M") in kB, for comparing."""
    if not rss:
        return 0.0
    scale = {"K": 1.0, "M": 1024.0, "G": 1024.0**2}.get(rss[-1], 1.0 / 1024.0)
    return float(rss.rstrip("KMG")) * scale
