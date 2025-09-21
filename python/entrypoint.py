#before running code, you must add "export PYTHONPATH=/scratch/x3018a03/MPM-STD/src/modules:$PYTHONPATH".
#Example: mpirun -np 1 python3 entrypoint.py
from mpi4py import MPI
import os
import numpy as np
from src.para_input_manager import make_para_input, clear_para_input
import time

import mpm_std


def main():
    comm = MPI.COMM_WORLD
    nproc = comm.Get_size()
    rank = comm.Get_rank()

    # Available master_setting value list. If you want to do manual setting, please refer python/src/master_settings.py
    master_settings = [
        # "POISSON_CHECK",
        # "AIJ_CaseH_H16",
        # "AIJ_CaseH_H32",
        # "AIJ_CaseH_H64",
        # "square_cylinder"
         "AIJ_CaseL_H8",
        # "AIJ_CaseL_H16",
        # "AIJ_CaseL_H32",
        # "Channel_XSEM",
        # "Channel_Periodic",
        # "Channel_Periodic_LES",
        # "RBC",
        # "Yeouido_toy",
        # "Yeouido",
        # "AIJcaseF"
    ]

    for setting in master_settings:
        if rank == 0:
            print(f"Running simulation with master_setting = {setting}")
            make_para_input(master_setting = setting,
                            MPI_procs = (1, 1, nproc))
        
        mpm_std.submodule.initial()
        mpm_std.submodule.continue_fileio('in')
        start = time.perf_counter()
        mpm_std.submodule.run_simulation()
        # mpm_std.submodule.poisson_check()
        end = time.perf_counter()
        if rank == 0:
            print(f"Master Setting {setting} - Total calculation time: {end - start:.2f} seconds")

        mpm_std.submodule.continue_fileio('out')
        mpm_std.submodule.clear()

        if rank == 0:
            clear_para_input()

if __name__ == "__main__":
    main()

        