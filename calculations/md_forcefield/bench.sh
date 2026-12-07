#!/bin/bash
# Speed test for step 4.1: 20 ps (timed over the last 10) of [BMIM][Tf2N] (CL&P, 20,000 atoms) and [BMIM][BF4] (OPLS) after minimisation, on 16, 32 and 64 ranks.
#SBATCH --job-name=md41bench
#SBATCH --partition=short
#SBATCH --nodes=1
#SBATCH --ntasks=64
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=%x_%j.log
module purge
# build first, without the GROMACS module: it loads python/3.9.16, which hides numpy from fftool
module load gcc/12.2.0 earth/miniconda3/25.9.1-3 nuclear/packmol/20.14.4
(cd "${SLURM_SUBMIT_DIR:-.}" && unset PYTHONPATH PYTHONHOME && python3 build.py bmim_tf2n_clp bmim_bf4_opls) || exit 1
module purge
module load bioinformatics/gromacs/2023.3-mpi
GMX="gmx_mpi -quiet"
cd "$SLURM_SUBMIT_DIR" || exit 1
for d in bmim_tf2n_clp bmim_bf4_opls; do
  B=bench_$d; rm -rf $B; mkdir $B; cd $B
  $GMX editconf -f ../$d/conf.pdb -o start.gro -box $(cat ../$d/box_nm.txt) -noc > editconf.log 2>&1
  cp ../$d/*.top ../$d/*.itp . 2>/dev/null
  $GMX grompp -f ../mdp/em.mdp -c start.gro -p topol.top -o em.tpr -maxwarn 1 > em.grompp.log 2>&1 || { tail -30 em.grompp.log; exit 1; }
  mpirun -np 32 $GMX mdrun -deffnm em -ntomp 1 > em.out 2>&1
  grep -E "Potential Energy|Maximum force|converged" em.log | tail -3
  cp ../mdp/nvt_hot.mdp nvt.mdp
  $GMX grompp -f nvt.mdp -c em.gro -p topol.top -o nvt.tpr -maxwarn 1 > nvt.grompp.log 2>&1 || { tail -30 nvt.grompp.log; exit 1; }
  grep -i -E "warning|note" -A2 nvt.grompp.log | head -20
  for np in 16 32 64; do
    mpirun -np $np $GMX mdrun -deffnm nvt_$np -s nvt.tpr -ntomp 1 -nsteps 20000 -resetstep 10000 -noconfout > nvt_$np.out 2>&1
    echo "$d np=$np $(grep Performance: nvt_$np.log | awk '{print $2 " ns/day"}')"
  done
  cd ..
done
