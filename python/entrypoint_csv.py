# 파일명: entrypoint_csv.py
# 실행 예시:
#   1) 환경변수 지정: export PYTHONPATH=/scratch/x3018a03/MPM-STD/src/modules:$PYTHONPATH
#   2) mpirun  python3 entrypoint_csv.py --input_csv=./pre_data/Yeouido/input.csv

import os
import csv
import argparse
import time
import numpy as np
from mpi4py import MPI

import mpm_std
from src.para_input_manager import make_para_input, clear_para_input

def run_simulation_from_csv(input_csv: str):
    """
    CSV 파일을 읽고, 각 row별로 파라미터 세트를 만들어 시뮬레이션을 수행합니다.
    """
    comm = MPI.COMM_WORLD
    nproc = comm.Get_size()
    rank = comm.Get_rank()

    # CSV 파일 읽기
    if rank == 0:
        print(f"[Rank 0] Reading CSV: {input_csv}")
    with open(input_csv, 'r', encoding='utf-8') as f:
        reader = csv.DictReader(f)
        data_rows = list(reader)

    # rank=0에서 data_rows를 저장 후, 모든 rank에게 broadcast
    data_rows = comm.bcast(data_rows if rank == 0 else None, root=0)

    # ------------------------------------
    # Loop over each row in the CSV
    # ------------------------------------
    for i, row in enumerate(data_rows):
        # CSV 컬럼명이 "No", "angle_COST", "Uh_mean", "T_0" 라고 가정
        # DictReader로 읽으면 문자열이므로 형 변환
        No_str = row["No"]  # 문자열
        angle_cost = float(row["angle_COST"])
        uh_mean = float(row["Uh_mean"])
        t0 = float(row["T_0"])

        # 경로나 다른 파라미터 구성
        dir_cont_filein = f"./output/Yeouido_{No_str}/1_continue/"
        dir_cont_fileout = f"./output/Yeouido_{No_str}/1_continue/"
        dir_instantfield = f"./output/Yeouido_{No_str}/2_instantfield/"
        dir_statistics = f"./output/Yeouido_{No_str}/3_statistics/"
        dir_surrogate = f"./output/Yeouido_{No_str}/4_surrogate/"

        # rank=0일 때만 make_para_input 호출
        if rank == 0:
            print(f"\n[Rank 0] ===== Running simulation #{i+1}/{len(data_rows)} =====")
            print(f"         No = {No_str}, angle_COST = {angle_cost}, Uh_mean = {uh_mean}, T_0 = {t0}")
            print(f"         Output dirs: {dir_cont_filein}, {dir_instantfield}, ...")

            make_para_input(
                master_setting = "Yeouido",       # Yeouido_dev 설정을 기본값으로 가져옴
                MPI_procs = (1, 1, nproc),       # 병렬 프로세스 개수
                angle_COST = angle_cost,         # CSV에서 읽은 값 사용
                Uh_mean = uh_mean,
                T_0 = t0,                        # CSV의 T_0 열에서 불러온 값
                dir_cont_filein = dir_cont_filein,
                dir_cont_fileout = dir_cont_fileout,
                dir_instantfield = dir_instantfield,
                dir_statistics = dir_statistics,
                dir_surrogate = dir_surrogate
            )

        # ------------------------------------
        #  실제 시뮬레이션(Fortran/CUDA) 호출
        # ------------------------------------
        mpm_std.submodule.initial()
        # in파일(파라미터) 반영
        mpm_std.submodule.continue_fileio('in')
        start = time.perf_counter()

        mpm_std.submodule.run_simulation()  # 여기서 실제 계산

        end = time.perf_counter()
        if rank == 0:
            print(f"[Rank 0] Simulation #{i+1} - Total calculation time: {end - start:.2f} seconds")

        # out 파일(결과) 작성
        mpm_std.submodule.continue_fileio('out')
        mpm_std.submodule.clear()

        # rank=0에서 PARA_INPUT.dat 삭제
        if rank == 0:
            clear_para_input()

    if rank == 0:
        print("\n[Rank 0] All simulations completed.")


def main():
    """
    main() 함수에서는 argparse 등을 통해 CSV 파일 경로를 입력 받고
    run_simulation_from_csv 함수를 호출합니다.
    """
    parser = argparse.ArgumentParser(description="Run MPM-STD simulations from CSV input.")
    parser.add_argument("--input_csv", type=str, default="input.csv",
                        help="CSV file path containing simulation parameters (No, angle_COST, Uh_mean, T_0).")
    args = parser.parse_args()

    run_simulation_from_csv(args.input_csv)


if __name__ == "__main__":
    main()
