import textwrap
import os
from src.master_settings import MASTER_SETTINGS
from mpi4py import MPI

def make_para_input(master_setting=None, **kwargs_manual):
    """
    전달받은 인자들을 사용하여 Fortran 스타일의 PARA_INPUT.dat 파일을 생성합니다.
    master_setting 인자가 지정되면, 미리 정의된 케이스 값을 kwarg에 덮어쓰며,
    수동으로 전달된 kwargs_manual이 최종적으로 우선합니다.
    """
    # master_setting에 정의된 값으로 초기화
    if master_setting is not None:
        if master_setting in MASTER_SETTINGS:
            # 1단계: master_setting 값으로 초기화
            kwargs = MASTER_SETTINGS[master_setting].copy()
            # 2단계: 수동 입력 kwargs가 최종적으로 덮어쓰기
            kwargs.update(kwargs_manual)
        else:
            raise ValueError(f"Unknown master setting: {master_setting}")
    else:
        # master_setting이 없는 경우, 수동 입력 kwargs 사용
        kwargs = kwargs_manual

    # 각 파라미터들을 kwargs에서 가져오며, 기본값은 필요에 따라 지정합니다.
    domain_size = kwargs.get("domain_size", (48.0, 20.0, 5.3))
    mesh = kwargs.get("mesh", (768, 320, 64))
    grid_style = kwargs.get("grid_style", {
        'pbc': (False, False, False),
        'grid': ('uniform','uniform','h_stretched'),
        'gamma': (3.0, 3.0, 5.0),
        'H_base': 1.0,
        'n3cut': 16
    })
    MPI_procs = kwargs.get("MPI_procs", (1, 1, 1))
    cuda_thread = kwargs.get("cuda_thread", (8, 8, 4))
    cuda_pascal_tdma_thread = kwargs.get("cuda_pascal_tdma_thread", (16, 16, 32))
    flow_style = kwargs.get("flow_style", 'UBL')
    momentum = kwargs.get("momentum", True)
    Nu = kwargs.get("Nu", 1.470e-5)
    energy = kwargs.get("energy", True)
    Alpha = kwargs.get("Alpha", 2.009e-5)
    Buoyancy = kwargs.get("Buoyancy", True)
    Beta = kwargs.get("Beta", 3.690e-3)
    Ground_T = kwargs.get("Ground_T", 25.0)
    Species = kwargs.get("Species", False)
    Nps = kwargs.get("Nps", 1)
    Diffusivity = kwargs.get("Diffusivity", 2.577e-4)
    q_species = kwargs.get("q_species", 1.0)
    non_dimensional = kwargs.get("non_dimensional", True)
    Re = kwargs.get("Re", 5470.0)
    Pr = kwargs.get("Pr", 0.71)
    Ri = kwargs.get("Ri", -0.04)
    Sc = kwargs.get("Sc", 1.0)
    timestepmax = kwargs.get("timestepmax", 300)
    tStart = kwargs.get("tStart", 0.0)
    dtStart = kwargs.get("dtStart", 5.0e-2)
    CFL_option = kwargs.get("CFL_option", 1)
    maxCFL = kwargs.get("maxCFL", 1.0)
    vper = kwargs.get("vper", 0.300000)
    les_model = kwargs.get("les_model", 'OFF')
    Cs = kwargs.get("Cs", 0.12)
    Pr_t = kwargs.get("Pr_t", 0.7)
    Sc_t = kwargs.get("Sc_t", 1.0)
    ib_model = kwargs.get("ib_model", 1)
    geometry_name = kwargs.get("geometry_name", 'AIJ_CaseL')
    ib_cell_check_plt = kwargs.get("ib_cell_check_plt", False)
    dir_IBM = kwargs.get("dir_IBM", './AIJ_CaseE/02_AIJ-caseE_new.plt')
    terr = kwargs.get("terr", False)
    n3cut_terr = kwargs.get("n3cut_terr", 20)
    dir_IBM_terr = kwargs.get("dir_IBM_terr", './AIJ_CaseE/02_AIJ-caseE_new.plt')
    Poisson_model = kwargs.get("Poisson_model", 'FFT')
    Inflow_model = kwargs.get("Inflow_model", 'XSEM-CSV')
    sigma = kwargs.get("sigma", 0.41)
    eps = kwargs.get("eps", 1e-5)
    angle_COST = kwargs.get("angle_COST", 90.0)
    Uh_mean = kwargs.get("Uh_mean", 10.0)
    T_0 = kwargs.get("T_0", 0.0)
    dir_Inflow = kwargs.get("dir_Inflow", './AIJ_CaseL/')
    wall_model = kwargs.get("wall_model", 'OFF')
    kappa = kwargs.get("kappa", 0.41)
    E_coeff = kwargs.get("E_coeff", 9.7)
    Spalding_B = kwargs.get("Spalding_B", 5.5)
    Beta_T = kwargs.get("Beta_T", 3.83)
    print_start_step = kwargs.get("print_start_step", 150)
    print_interval_step = kwargs.get("print_interval_step", 150)
    instant2d = kwargs.get("instant2d", True)
    instant3d = kwargs.get("instant3d", True)
    stride_3D = kwargs.get("stride_3D", 1)
    division = kwargs.get("division", 9)
    monitor_stride = kwargs.get("monitor_stride", 100)
    stat_1d = kwargs.get("stat_1d", False)
    stat_2d = kwargs.get("stat_2d", False)
    stat_3d = kwargs.get("stat_3d", False)
    surrogate = kwargs.get("surrogate", True)
    ContinueFilein = kwargs.get("ContinueFilein", False)
    ContinueFileout = kwargs.get("ContinueFileout", True)
    dir_cont_filein = kwargs.get("dir_cont_filein", './data/1_continue/')
    dir_cont_fileout = kwargs.get("dir_cont_fileout", './data/1_continue/')
    dir_instantfield = kwargs.get("dir_instantfield", './data/2_instantfield/')
    dir_statistics = kwargs.get("dir_statistics", './data/3_statistics/')
    dir_surrogate = kwargs.get("dir_surrogate", './output/4_surrogate/')

    # 언패킹: 그룹화된 변수들
    L1, L2, L3 = domain_size
    n1m, n2m, n3m = mesh
    pbc1, pbc2, pbc3 = grid_style['pbc']
    grid1, grid2, grid3 = grid_style['grid']
    gamma1, gamma2, gamma3 = grid_style['gamma']
    H_base = grid_style['H_base']
    n3cut = grid_style['n3cut']
    np1, np2, np3 = MPI_procs
    thread_in_x, thread_in_y, thread_in_z = cuda_thread

    # 별도로 전달된 cuda_pascal_tdma_thread 언패킹
    thread_in_x_pascal, thread_in_y_pascal, thread_in_fft_pascal = cuda_pascal_tdma_thread

    # Grid 체크 (예: Poisson FFT All-to-All 통신 조건)
    if n1m < (2 * np1 * np3 - 2):
        raise ValueError("n1m은 Poisson FFT All-to-All 통신을 위해 2*np1*np3 - 2 이상이어야 합니다.")
    if n1m % 2 != 0 or n2m % 2 != 0 or n3m % 2 != 0:
        raise ValueError("n1m, n2m, n3m 모두 짝수여야 합니다.")
    comm = MPI.COMM_WORLD
    total_ranks = comm.Get_size()
    if np1 * np2 * np3 != total_ranks:
        raise ValueError(f"MPI rank mismatch: np1*np2*np3 ({np1 * np2 * np3}) does not equal total MPI ranks ({total_ranks}).")

    # 헬퍼 함수들
    def bool_to_fortran(val):
        return ".true." if val else ".false."

    def format_float(val, precision=3):
        if abs(val) < 1e-3 or abs(val) >= 1e4:
            s = f"{val:.{precision+2}e}"
            parts = s.split("e")
            base = parts[0]
            exp = parts[1].replace("+", "").lstrip("0")
            return f"{base}d{exp}"
        else:
            return f"{val:.{precision}f}d0"

    # PARA_INPUT.dat 파일 내용 생성
    para_input = textwrap.dedent(f"""&domain_size
L1 = {format_float(L1)}
L2 = {format_float(L2)}
L3 = {format_float(L3)}
/

&mesh
n1m = {n1m}
n2m = {n2m}
n3m = {n3m}
/

&grid_style
pbc1 = {bool_to_fortran(pbc1)}
pbc2 = {bool_to_fortran(pbc2)}
pbc3 = {bool_to_fortran(pbc3)}
grid1 = '{grid1}'
grid2 = '{grid2}'
grid3 = '{grid3}'
gamma1 = {format_float(gamma1)}
gamma2 = {format_float(gamma2)}
gamma3 = {format_float(gamma3)}
H_base = {H_base:.1f}
n3cut  = {n3cut}
/

&MPI_procs
np1 = {np1}
np2 = {np2}
np3 = {np3}
/

&cuda_thread
thread_in_x = {thread_in_x}
thread_in_y = {thread_in_y}
thread_in_z = {thread_in_z}
/

&cuda_pascal_tdma_thread
thread_in_x_pascal = {thread_in_x_pascal}
thread_in_y_pascal = {thread_in_y_pascal}
thread_in_fft_pascal = {thread_in_fft_pascal}
/

&flow_style
problem = '{flow_style}'
/

&momentum_eq
momentum = {bool_to_fortran(momentum)}
Nu = {format_float(Nu, precision=3)}
/

&energy_eq
energy = {bool_to_fortran(energy)}
Alpha = {format_float(Alpha, precision=3)}
Buoyancy = {bool_to_fortran(Buoyancy)}
Beta     = {format_float(Beta, precision=3)}
Ground_T = {format_float(Ground_T)}
/

&species_eq
Species = {bool_to_fortran(Species)}
Nps = {Nps}
Diffusivity = {format_float(Diffusivity, precision=3)}
q_species = {format_float(q_species)}
/

&non_dimensional_form
non_dimensional = {bool_to_fortran(non_dimensional)}
Re = {format_float(Re)}
Pr = {format_float(Pr)}
Ri = {format_float(Ri)}
Sc = {format_float(Sc)}
/

&time_setting
timestepmax = {timestepmax}
tStart = {format_float(tStart, precision=2)}
dtStart = {format_float(dtStart, precision=2)}
CFL_option = {CFL_option}
maxCFL = {format_float(maxCFL)}
/

&turbulence
vper   = {vper:.6f}
/

&les
les_model = '{les_model}'
Cs = {format_float(Cs, precision=2)}
Pr_t = {format_float(Pr_t, precision=2)}
Sc_t = {format_float(Sc_t)}
/

&IBM
ib_model = {ib_model}
geometry_name = '{geometry_name}'
ib_cell_check_plt = {bool_to_fortran(ib_cell_check_plt)}
dir_IBM = '{dir_IBM}'
terr = {bool_to_fortran(terr)}
n3cut_terr = {n3cut_terr}
dir_IBM_terr = '{dir_IBM_terr}'
/

&Poisson
Poisson_model = '{Poisson_model}'
/

&Inflow
Inflow_model = '{Inflow_model}'
sigma = {format_float(sigma, precision=2)}
eps   = {format_float(eps, precision=1)}
angle_COST = {format_float(angle_COST)}
Uh_mean = {format_float(Uh_mean)}
T_0 = {format_float(T_0)}
dir_Inflow = '{dir_Inflow}'
/

&wall_function
wall_model = '{wall_model}'
kappa = {format_float(kappa, precision=2)}
E_coeff = {format_float(E_coeff, precision=1)}
Spalding_B = {format_float(Spalding_B, precision=1)}
Beta_T = {format_float(Beta_T, precision=2)}
/

&post_option
print_start_step = {print_start_step}
print_interval_step = {print_interval_step}
/

&instantaneous
instant2d = {bool_to_fortran(instant2d)}
instant3d = {bool_to_fortran(instant3d)}
stride_3D = {stride_3D}
division = {division}
monitor_stride = {monitor_stride}
/

&statistics
stat_1d = {bool_to_fortran(stat_1d)}
stat_2d = {bool_to_fortran(stat_2d)}
stat_3d = {bool_to_fortran(stat_3d)}
surrogate = {bool_to_fortran(surrogate)}
/

&fileout
ContinueFilein = {bool_to_fortran(ContinueFilein)}
ContinueFileout = {bool_to_fortran(ContinueFileout)}
/

&directories
dir_cont_filein = '{dir_cont_filein}'
dir_cont_fileout = '{dir_cont_fileout}'
dir_instantfield = '{dir_instantfield}'
dir_statistics = '{dir_statistics}'
dir_surrogate = '{dir_surrogate}'
/
""")

    with open("PARA_INPUT.dat", "w") as f:
        f.write(para_input)
        print("PARA_INPUT.dat is generated.")


def clear_para_input():
    """PARA_INPUT.dat 파일이 존재하면 삭제하는 서브루틴"""
    file_path = "PARA_INPUT.dat"
    if os.path.exists(file_path):
        os.remove(file_path)
        print("Delete PARA_INPUT.dat.")