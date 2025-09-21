# MPM-STD Simulation Runner (`entrypoint.py`)

This script runs simulations using the `mpm_std` module, utilizing either predefined configurations (`master_setting`) or custom parameters specified directly in the code.

## Prerequisites

Ensure the `src/modules` directory is in your `PYTHONPATH`:

```bash
export PYTHONPATH=/path/to/MPM-STD/src/modules:$PYTHONPATH
```

Replace `/path/to/MPM-STD` with the actual path to your project.

## Using Predefined `master_settings`

The script, by default, iterates through a list of `master_settings` strings (e.g., `"AIJ_CaseH_H32"`). For each setting:

1.  `make_para_input(master_setting=setting, ...)` generates the simulation parameters based on the predefined configuration associated with the `setting` string.
2.  The simulation runs using these parameters.

```python
# entrypoint.py excerpt (Default Behavior)

# [...] imports and MPI setup

def main():
    # [...] MPI setup

    # List of predefined settings
    master_settings = [
        "AIJ_CaseH_H32",
        # other settings...
    ]

    # Loop through predefined settings
    for setting in master_settings:
        if rank == 0:
            print(f"Running simulation with master_setting = {setting}")
            # Generates parameters based on the 'setting' string
            make_para_input(master_setting = setting,
                            MPI_procs = (1, 1, nproc))

        comm.Barrier()

        # --- Simulation execution ---
        mpm_std.submodule.initial()
        mpm_std.submodule.continue_fileio('in')
        # [...] run simulation
        mpm_std.submodule.continue_fileio('out')
        mpm_std.submodule.clear()
        # --- End Simulation ---

        comm.Barrier()

        if rank == 0:
            clear_para_input()

# [...] rest of the script
```

## Overriding `master_settings` with Custom Parameters

To use specific parameters instead of a predefined `master_setting`, **modify the `entrypoint.py` script directly**.

1.  Remove or comment out the loop iterating through `master_settings`.
2.  Call `make_para_input` **once** directly within the `if rank == 0:` block, passing your desired parameters as keyword arguments. Any arguments you provide will override defaults or values from a `master_setting`.

**Example Modification:**

```python
# entrypoint.py excerpt (Custom Parameters)

# [...] imports and MPI setup

def main():
    comm = MPI.COMM_WORLD
    nproc = comm.Get_size()
    rank = comm.Get_rank()

    # --- REMOVED master_settings list and loop ---

    if rank == 0:
        print("Running simulation with custom parameters")
        # Call make_para_input directly with desired arguments.
        # These arguments define the simulation setup.
        make_para_input(
            # master_setting=None, # Optional: explicitly nullify
            domain_size=(48.0, 20.0, 5.3),
            mesh=(384, 160, 32),
            grid_style={
                'pbc': (False, False, False),
                'grid': ('uniform', 'uniform', 'h_stretched'),
                'gamma': (3.0, 3.0, 5.0),
                'H_base': 1.0,
                'n3cut': 8
            },
            MPI_procs=(1, 1, nproc), # Use nproc dynamically
            # --- Add ALL other required parameters here ---
            flow_style="UBL",
            momentum=True, Nu=1.470e-5,
            # ... (include all necessary parameters from your example)
            dir_surrogate='./output/4_surrogate/'
        )

    comm.Barrier() # Sync processes

    # --- Simulation execution steps (same as before) ---
    mpm_std.submodule.initial()
    mpm_std.submodule.continue_fileio('in')
    start = time.perf_counter()
    mpm_std.submodule.run_simulation()
    end = time.perf_counter()
    if rank == 0:
        print(f"Custom Setting - Total calculation time: {end - start:.2f} seconds")
    mpm_std.submodule.continue_fileio('out')
    mpm_std.submodule.clear()
    # --- End Simulation execution steps ---

    comm.Barrier() # Sync processes

    if rank == 0:
        clear_para_input() # Clean up inputs

if __name__ == "__main__":
    main()
```

This approach allows you to define a specific simulation setup by directly modifying the script's parameter generation step.
```