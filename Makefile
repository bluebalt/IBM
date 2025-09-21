# Top-Level Makefile --------------------------------------------------

include ./Makefile.inc

SRC_DIR := src
RUN_DIR := run
PY_DIR  := python

ABS_PY_DIR  := $(CURDIR)/$(PY_DIR)
ABS_RUN_DIR := $(CURDIR)/$(RUN_DIR)
ABS_MOD_DIR := $(CURDIR)/$(SRC_DIR)/modules

.PHONY: all
all: build_src
	@echo "Build completed."

# --------------------------------------------------------------------
.PHONY: build_src f2py
build_src:
	$(MAKE) -C $(SRC_DIR) all

f2py:
	$(MAKE) -C $(SRC_DIR) f2py

# --------------------------------------------------------------------
.PHONY: exe f2py_exe
exe:
	mpirun --wdir $(ABS_RUN_DIR) a.out

f2py_exe:
	mpirun --wdir $(ABS_PY_DIR) \
	        env PYTHONPATH=$(ABS_MOD_DIR):$$PYTHONPATH \
	        python3 ./entrypoint.py

# --------------------------------------------------------------------
.PHONY: clean rm
clean:
	$(MAKE) -C $(SRC_DIR) clean
	@echo "Removing run/python outputs and caches..."
	$(RM) -rf $(RUN_DIR)/a.out $(RUN_DIR)/output*
	$(RM) -rf $(PY_DIR)/output* $(PY_DIR)/PARA_INPUT.dat $(PY_DIR)/temp*
	@find . -type d -name "__pycache__" -exec $(RM) -rf {} +
	@echo "Top-level clean finished."

rm:
	$(MAKE) -C $(SRC_DIR) rm
	@echo "Removing run/python outputs..."
	$(RM) -rf $(RUN_DIR)/output*
	$(RM) -rf $(PY_DIR)/output* $(PY_DIR)/temp* $(PY_DIR)/PARA_INPUT.dat
	@echo "Data removal finished."
