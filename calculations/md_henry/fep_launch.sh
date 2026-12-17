# How the lambda windows of step 4.2 are launched. Sourced by submit.sh just before the windows start (not when the
# job is submitted), so it can still be changed while a job waits in the queue; fep_test.sh uses the same function.
#   run_windows "<dir> <dir> ..." <maxh> [extra mdrun options]      (needs GMX set, and runs inside the job)
# One MPI rank with NT_WIN OpenMP threads per window, so no domain decomposition. With 3 ranks per window (1.5 nm
# domains in the 4.6 nm box) the fully decoupled window lam_20 of bmim_tf2n_q1 crashed twice on 16 Dec after about
# 60 ps: "There are 2 perturbed, excluded non-bonded pair interactions beyond the pair-list cut-off" (GROMACS 2023.3).
# Only there does the CO2 move as a free particle (several nm per 100 ps), crossing the domain boundaries constantly.
# No CPU pinning (I_MPI_PIN=0; the GROMACS module's mpirun is Intel MPI 2021.10, not OpenMPI): SLURM on Mahameru
# does not confine a job to its cores (a job may use all 128 CPUs of the shared node), and Intel MPI's default
# pinning put all 3 threads of a window on one CPU, shared with other users' jobs (test of 17 Dec), so the threads
# are left to the Linux scheduler.
NT_WIN=3
run_windows() {
    local dirs="$1" maxh="$2"; shift 2
    local n; n=$(echo $dirs | wc -w)
    I_MPI_PIN=0 mpirun -np $n \
        $GMX mdrun -multidir $dirs -deffnm fep -cpi fep.cpt -maxh "$maxh" -ntomp $NT_WIN -pin off "$@"
}
