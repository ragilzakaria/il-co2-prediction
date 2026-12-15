#!/bin/bash
# Widom insertion test: 20 frames (one per ns of the 20 ns production run) x nsteps insertions, single thread.
#   nohup nice -n 15 ./tpi_test.sh bmim_bf4_clp bmim_tf2n_clp > tpi_test.log 2>&1 &
module load bioinformatics/gromacs/2023.3-mpi >/dev/null 2>&1
G=gmx_mpi
for s in "$@"; do
    echo "== $s $(date +%H:%M:%S)"
    mkdir -p $s/tpi && cd $s/tpi || exit 1
    cp ~/md_henry/co2_epm2.itp . && python3 ~/md_henry/make_top.py ../topol.top topol_co2.top > /dev/null
    $G insert-molecules -f ../npt_prod.gro -ci ~/md_henry/co2.gro -nmol 1 -try 1000 -seed 1 -o conf_co2.gro > insert.log 2>&1
    $G grompp -f ../../tpi.mdp -c conf_co2.gro -p topol_co2.top -o tpi.tpr -maxwarn 2 > grompp.log 2>&1 || { tail -5 grompp.log; cd ../..; continue; }
    echo System | $G trjconv -f ../npt_prod.xtc -s ../npt_prod.tpr -dt 1000 -o frames.xtc -quiet > /dev/null 2>&1
    $G mdrun -s tpi.tpr -rerun frames.xtc -tpi tpi.xvg -tpid tpidist.xvg -deffnm tpi -ntomp 1 > mdrun.out 2>&1
    grep -v "^[@#]" tpi.xvg | tail -1
    cd ../..
done
echo "TPI_DONE $(date +%H:%M:%S)"
