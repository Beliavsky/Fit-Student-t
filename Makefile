FC       = gfortran
FFLAGS   = -std=f2018 -O2 -Wall -Wextra -fcheck=all
MODDIR   = buildmods

FIT_DENSITY_TEST_TARGET = xfit_density_test.exe
FIT_T_TARGET = xfit_t.exe
FIT_T_CTYPES_TARGET = fit_t_ctypes.dll
FIT_T_DOF_CTYPES_TARGET = fit_t_dof_ctypes.dll

FIT_DENSITY_TEST_OBJECTS = $(MODDIR)/kind.o \
                           $(MODDIR)/fit_density.o \
                           $(MODDIR)/xfit_density_test.o

FIT_T_OBJECTS = $(MODDIR)/kind.o \
                $(MODDIR)/fit_density.o \
                $(MODDIR)/xfit_t.o

FIT_T_CTYPES_OBJECTS = $(MODDIR)/kind.o \
                       $(MODDIR)/fit_density.o \
                       $(MODDIR)/fit_t_ctypes.o

FIT_T_DOF_CTYPES_OBJECTS = $(MODDIR)/kind.o \
                           $(MODDIR)/fit_t_dof_ctypes.o

.PHONY: all data fit-density-test fit-t fit-t-ctypes fit-t-dof-ctypes \
        run-data run-fit-density-test run-fit-t run-fit-t-ctypes \
        run-fit-t-dof-ctypes clean

all: fit-density-test fit-t fit-t-ctypes fit-t-dof-ctypes

data: run-data

fit-density-test: $(FIT_DENSITY_TEST_TARGET)

fit-t: $(FIT_T_TARGET)

fit-t-ctypes: $(FIT_T_CTYPES_TARGET)

fit-t-dof-ctypes: $(FIT_T_DOF_CTYPES_TARGET)

$(MODDIR):
	mkdir "$(MODDIR)"

$(FIT_DENSITY_TEST_TARGET): $(FIT_DENSITY_TEST_OBJECTS)
	$(FC) $(FFLAGS) -o $@ $(FIT_DENSITY_TEST_OBJECTS)

$(FIT_T_TARGET): $(FIT_T_OBJECTS)
	$(FC) $(FFLAGS) -o $@ $(FIT_T_OBJECTS)

$(FIT_T_CTYPES_TARGET): $(FIT_T_CTYPES_OBJECTS)
	$(FC) $(FFLAGS) -shared -o $@ $(FIT_T_CTYPES_OBJECTS)

$(FIT_T_DOF_CTYPES_TARGET): $(FIT_T_DOF_CTYPES_OBJECTS)
	$(FC) $(FFLAGS) -shared -o $@ $(FIT_T_DOF_CTYPES_OBJECTS)

$(MODDIR)/kind.o: kind.f90 | $(MODDIR)
	$(FC) $(FFLAGS) -J$(MODDIR) -c $< -o $@

$(MODDIR)/fit_density.o: fit_density.f90 $(MODDIR)/kind.o | $(MODDIR)
	$(FC) $(FFLAGS) -J$(MODDIR) -I$(MODDIR) -c $< -o $@

$(MODDIR)/xfit_density_test.o: xfit_density_test.f90 $(MODDIR)/kind.o $(MODDIR)/fit_density.o | $(MODDIR)
	$(FC) $(FFLAGS) -J$(MODDIR) -I$(MODDIR) -c $< -o $@

$(MODDIR)/xfit_t.o: xfit_t.f90 $(MODDIR)/kind.o $(MODDIR)/fit_density.o | $(MODDIR)
	$(FC) $(FFLAGS) -J$(MODDIR) -I$(MODDIR) -c $< -o $@

$(MODDIR)/fit_t_ctypes.o: fit_t_ctypes.f90 $(MODDIR)/kind.o $(MODDIR)/fit_density.o | $(MODDIR)
	$(FC) $(FFLAGS) -J$(MODDIR) -I$(MODDIR) -c $< -o $@

$(MODDIR)/fit_t_dof_ctypes.o: fit_t_dof_ctypes.f90 $(MODDIR)/kind.o | $(MODDIR)
	$(FC) $(FFLAGS) -J$(MODDIR) -I$(MODDIR) -c $< -o $@

run-data run-fit-density-test: $(FIT_DENSITY_TEST_TARGET)
	./$(FIT_DENSITY_TEST_TARGET)

run-fit-t: $(FIT_T_TARGET)
	./$(FIT_T_TARGET)

run-fit-t-ctypes: $(FIT_T_CTYPES_TARGET)
	python xfit_t_ctypes.py

run-fit-t-dof-ctypes: $(FIT_T_DOF_CTYPES_TARGET)
	python xfit_t_dof_ctypes.py

clean:
	del /Q "$(FIT_DENSITY_TEST_TARGET)" "$(FIT_T_TARGET)" "$(FIT_T_CTYPES_TARGET)" "$(FIT_T_DOF_CTYPES_TARGET)" 2>NUL || exit 0
	del /Q "$(MODDIR)\*.o" "$(MODDIR)\*.mod" "$(MODDIR)\*.mod0" 2>NUL || exit 0
