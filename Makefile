FC       = gfortran
FFLAGS   = -std=f2018 -O2 -Wall -Wextra -fcheck=all
MODDIR   = C:/Users/Vivek/.codex/memories/regime_switching_mods
TARGET   = xmarkov_autoreg_n_regimes.exe
SIM_TARGET = xsim_markov_autoreg_n_regimes.exe
MARKOV_NORMAL_TARGET = xmarkov.exe
AR_MIXERR_TARGET = xar_mixture_errors.exe
MIX_TARGET = xmixture_autoreg_n_regimes.exe
SIM_MIX_TARGET = xsim_mixture_autoreg_n_regimes.exe
NORMAL_MIX_TARGET = xmixture.exe
FIT_DENSITY_TEST_TARGET = xfit_density_test.exe
FIT_T_TARGET = xfit_t.exe
FIT_T_CTYPES_TARGET = fit_t_ctypes.dll
FIT_T_DOF_CTYPES_TARGET = fit_t_dof_ctypes.dll

SOURCES = kind.f90 csv_date.f90 stats_utils.f90 ar_model.f90 markov_ar.f90 markov_ar_sim.f90 markov_normal.f90 mixture_ar.f90 mixture_ar_sim.f90 mixture_normal.f90 fit_density.f90 fit_t_ctypes.f90 fit_t_dof_ctypes.f90 reporting.f90 xmarkov_autoreg_n_regimes.f90 xsim_markov_autoreg_n_regimes.f90 xmarkov.f90 xar_mixture_errors.f90 xmixture_autoreg_n_regimes.f90 xsim_mixture_autoreg_n_regimes.f90 xmixture.f90 xfit_density_test.f90 xfit_t.f90
OBJECTS = $(MODDIR)/kind.o \
          $(MODDIR)/csv_date.o \
          $(MODDIR)/stats_utils.o \
          $(MODDIR)/ar_model.o \
          $(MODDIR)/markov_ar.o \
          $(MODDIR)/markov_normal.o \
          $(MODDIR)/mixture_ar.o \
          $(MODDIR)/mixture_normal.o \
          $(MODDIR)/reporting.o \
          $(MODDIR)/xmarkov_autoreg_n_regimes.o
SIM_OBJECTS = $(MODDIR)/kind.o \
              $(MODDIR)/stats_utils.o \
              $(MODDIR)/ar_model.o \
              $(MODDIR)/markov_ar.o \
              $(MODDIR)/markov_ar_sim.o \
              $(MODDIR)/markov_normal.o \
              $(MODDIR)/mixture_ar.o \
              $(MODDIR)/mixture_normal.o \
              $(MODDIR)/reporting.o \
              $(MODDIR)/xsim_markov_autoreg_n_regimes.o
MARKOV_NORMAL_OBJECTS = $(MODDIR)/kind.o \
                        $(MODDIR)/csv_date.o \
                        $(MODDIR)/stats_utils.o \
                        $(MODDIR)/ar_model.o \
                        $(MODDIR)/markov_ar.o \
                        $(MODDIR)/markov_normal.o \
                        $(MODDIR)/mixture_ar.o \
                        $(MODDIR)/mixture_normal.o \
                        $(MODDIR)/reporting.o \
                        $(MODDIR)/xmarkov.o
AR_MIXERR_OBJECTS = $(MODDIR)/kind.o \
                    $(MODDIR)/csv_date.o \
                    $(MODDIR)/stats_utils.o \
                    $(MODDIR)/ar_model.o \
                    $(MODDIR)/markov_ar.o \
                    $(MODDIR)/markov_normal.o \
                    $(MODDIR)/mixture_ar.o \
                    $(MODDIR)/mixture_normal.o \
                    $(MODDIR)/reporting.o \
                    $(MODDIR)/xar_mixture_errors.o
MIX_OBJECTS = $(MODDIR)/kind.o \
              $(MODDIR)/csv_date.o \
              $(MODDIR)/stats_utils.o \
              $(MODDIR)/ar_model.o \
              $(MODDIR)/markov_ar.o \
              $(MODDIR)/markov_normal.o \
              $(MODDIR)/mixture_ar.o \
              $(MODDIR)/mixture_normal.o \
              $(MODDIR)/reporting.o \
              $(MODDIR)/xmixture_autoreg_n_regimes.o
SIM_MIX_OBJECTS = $(MODDIR)/kind.o \
                  $(MODDIR)/stats_utils.o \
                  $(MODDIR)/ar_model.o \
                  $(MODDIR)/markov_ar.o \
                  $(MODDIR)/markov_normal.o \
                  $(MODDIR)/mixture_ar.o \
                  $(MODDIR)/mixture_ar_sim.o \
                  $(MODDIR)/mixture_normal.o \
                  $(MODDIR)/reporting.o \
                  $(MODDIR)/xsim_mixture_autoreg_n_regimes.o
NORMAL_MIX_OBJECTS = $(MODDIR)/kind.o \
                     $(MODDIR)/csv_date.o \
                     $(MODDIR)/stats_utils.o \
                     $(MODDIR)/ar_model.o \
                     $(MODDIR)/markov_ar.o \
                     $(MODDIR)/markov_normal.o \
                     $(MODDIR)/mixture_ar.o \
                     $(MODDIR)/mixture_normal.o \
                     $(MODDIR)/reporting.o \
                     $(MODDIR)/xmixture.o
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

.PHONY: all sim markov-normal ar-mixture-errors mixture sim-mixture normal-mixture fit-density-test fit-t fit-t-ctypes fit-t-dof-ctypes both run run-sim run-markov-normal run-ar-mixture-errors run-mixture run-sim-mixture run-normal-mixture run-fit-density-test run-fit-t run-fit-t-ctypes run-fit-t-dof-ctypes clean

all: $(TARGET)

sim: $(SIM_TARGET)

markov-normal: $(MARKOV_NORMAL_TARGET)

ar-mixture-errors: $(AR_MIXERR_TARGET)

mixture: $(MIX_TARGET)

sim-mixture: $(SIM_MIX_TARGET)

normal-mixture: $(NORMAL_MIX_TARGET)

fit-density-test: $(FIT_DENSITY_TEST_TARGET)

fit-t: $(FIT_T_TARGET)

fit-t-ctypes: $(FIT_T_CTYPES_TARGET)

fit-t-dof-ctypes: $(FIT_T_DOF_CTYPES_TARGET)

both: $(TARGET) $(SIM_TARGET) $(MARKOV_NORMAL_TARGET) $(AR_MIXERR_TARGET) $(MIX_TARGET) $(SIM_MIX_TARGET) $(NORMAL_MIX_TARGET) $(FIT_DENSITY_TEST_TARGET) $(FIT_T_TARGET) $(FIT_T_CTYPES_TARGET) $(FIT_T_DOF_CTYPES_TARGET)

$(MODDIR):
	mkdir "$(MODDIR)"

$(TARGET): $(OBJECTS)
	$(FC) $(FFLAGS) -o $@ $(OBJECTS)

$(SIM_TARGET): $(SIM_OBJECTS)
	$(FC) $(FFLAGS) -o $@ $(SIM_OBJECTS)

$(MARKOV_NORMAL_TARGET): $(MARKOV_NORMAL_OBJECTS)
	$(FC) $(FFLAGS) -o $@ $(MARKOV_NORMAL_OBJECTS)

$(AR_MIXERR_TARGET): $(AR_MIXERR_OBJECTS)
	$(FC) $(FFLAGS) -o $@ $(AR_MIXERR_OBJECTS)

$(MIX_TARGET): $(MIX_OBJECTS)
	$(FC) $(FFLAGS) -o $@ $(MIX_OBJECTS)

$(SIM_MIX_TARGET): $(SIM_MIX_OBJECTS)
	$(FC) $(FFLAGS) -o $@ $(SIM_MIX_OBJECTS)

$(NORMAL_MIX_TARGET): $(NORMAL_MIX_OBJECTS)
	$(FC) $(FFLAGS) -o $@ $(NORMAL_MIX_OBJECTS)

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

$(MODDIR)/csv_date.o: csv_date.f90 $(MODDIR)/kind.o | $(MODDIR)
	$(FC) $(FFLAGS) -J$(MODDIR) -I$(MODDIR) -c $< -o $@

$(MODDIR)/stats_utils.o: stats_utils.f90 $(MODDIR)/kind.o | $(MODDIR)
	$(FC) $(FFLAGS) -J$(MODDIR) -I$(MODDIR) -c $< -o $@

$(MODDIR)/ar_model.o: ar_model.f90 $(MODDIR)/kind.o $(MODDIR)/stats_utils.o | $(MODDIR)
	$(FC) $(FFLAGS) -J$(MODDIR) -I$(MODDIR) -c $< -o $@

$(MODDIR)/markov_ar.o: markov_ar.f90 $(MODDIR)/kind.o $(MODDIR)/stats_utils.o | $(MODDIR)
	$(FC) $(FFLAGS) -J$(MODDIR) -I$(MODDIR) -c $< -o $@

$(MODDIR)/markov_ar_sim.o: markov_ar_sim.f90 $(MODDIR)/kind.o | $(MODDIR)
	$(FC) $(FFLAGS) -J$(MODDIR) -I$(MODDIR) -c $< -o $@

$(MODDIR)/markov_normal.o: markov_normal.f90 $(MODDIR)/kind.o $(MODDIR)/stats_utils.o | $(MODDIR)
	$(FC) $(FFLAGS) -J$(MODDIR) -I$(MODDIR) -c $< -o $@

$(MODDIR)/mixture_ar.o: mixture_ar.f90 $(MODDIR)/kind.o $(MODDIR)/stats_utils.o | $(MODDIR)
	$(FC) $(FFLAGS) -J$(MODDIR) -I$(MODDIR) -c $< -o $@

$(MODDIR)/mixture_ar_sim.o: mixture_ar_sim.f90 $(MODDIR)/kind.o | $(MODDIR)
	$(FC) $(FFLAGS) -J$(MODDIR) -I$(MODDIR) -c $< -o $@

$(MODDIR)/mixture_normal.o: mixture_normal.f90 $(MODDIR)/kind.o $(MODDIR)/stats_utils.o | $(MODDIR)
	$(FC) $(FFLAGS) -J$(MODDIR) -I$(MODDIR) -c $< -o $@

$(MODDIR)/fit_density.o: fit_density.f90 $(MODDIR)/kind.o | $(MODDIR)
	$(FC) $(FFLAGS) -J$(MODDIR) -I$(MODDIR) -c $< -o $@

$(MODDIR)/reporting.o: reporting.f90 $(MODDIR)/kind.o $(MODDIR)/ar_model.o $(MODDIR)/markov_ar.o $(MODDIR)/markov_normal.o $(MODDIR)/mixture_ar.o $(MODDIR)/mixture_normal.o | $(MODDIR)
	$(FC) $(FFLAGS) -J$(MODDIR) -I$(MODDIR) -c $< -o $@

$(MODDIR)/xmarkov_autoreg_n_regimes.o: xmarkov_autoreg_n_regimes.f90 $(MODDIR)/kind.o $(MODDIR)/csv_date.o $(MODDIR)/stats_utils.o $(MODDIR)/ar_model.o $(MODDIR)/markov_ar.o $(MODDIR)/mixture_ar.o $(MODDIR)/reporting.o | $(MODDIR)
	$(FC) $(FFLAGS) -J$(MODDIR) -I$(MODDIR) -c $< -o $@

$(MODDIR)/xsim_markov_autoreg_n_regimes.o: xsim_markov_autoreg_n_regimes.f90 $(MODDIR)/kind.o $(MODDIR)/ar_model.o $(MODDIR)/markov_ar.o $(MODDIR)/markov_ar_sim.o $(MODDIR)/mixture_ar.o $(MODDIR)/reporting.o | $(MODDIR)
	$(FC) $(FFLAGS) -J$(MODDIR) -I$(MODDIR) -c $< -o $@

$(MODDIR)/xmarkov.o: xmarkov.f90 $(MODDIR)/kind.o $(MODDIR)/csv_date.o $(MODDIR)/stats_utils.o $(MODDIR)/markov_normal.o $(MODDIR)/reporting.o | $(MODDIR)
	$(FC) $(FFLAGS) -J$(MODDIR) -I$(MODDIR) -c $< -o $@

$(MODDIR)/xar_mixture_errors.o: xar_mixture_errors.f90 $(MODDIR)/kind.o $(MODDIR)/csv_date.o $(MODDIR)/stats_utils.o $(MODDIR)/ar_model.o $(MODDIR)/mixture_ar.o $(MODDIR)/reporting.o | $(MODDIR)
	$(FC) $(FFLAGS) -J$(MODDIR) -I$(MODDIR) -c $< -o $@

$(MODDIR)/xmixture_autoreg_n_regimes.o: xmixture_autoreg_n_regimes.f90 $(MODDIR)/kind.o $(MODDIR)/csv_date.o $(MODDIR)/stats_utils.o $(MODDIR)/ar_model.o $(MODDIR)/mixture_ar.o $(MODDIR)/reporting.o | $(MODDIR)
	$(FC) $(FFLAGS) -J$(MODDIR) -I$(MODDIR) -c $< -o $@

$(MODDIR)/xsim_mixture_autoreg_n_regimes.o: xsim_mixture_autoreg_n_regimes.f90 $(MODDIR)/kind.o $(MODDIR)/ar_model.o $(MODDIR)/mixture_ar.o $(MODDIR)/mixture_ar_sim.o $(MODDIR)/reporting.o | $(MODDIR)
	$(FC) $(FFLAGS) -J$(MODDIR) -I$(MODDIR) -c $< -o $@

$(MODDIR)/xmixture.o: xmixture.f90 $(MODDIR)/kind.o $(MODDIR)/csv_date.o $(MODDIR)/stats_utils.o $(MODDIR)/mixture_normal.o $(MODDIR)/reporting.o | $(MODDIR)
	$(FC) $(FFLAGS) -J$(MODDIR) -I$(MODDIR) -c $< -o $@

$(MODDIR)/xfit_density_test.o: xfit_density_test.f90 $(MODDIR)/kind.o $(MODDIR)/fit_density.o | $(MODDIR)
	$(FC) $(FFLAGS) -J$(MODDIR) -I$(MODDIR) -c $< -o $@

$(MODDIR)/xfit_t.o: xfit_t.f90 $(MODDIR)/kind.o $(MODDIR)/fit_density.o | $(MODDIR)
	$(FC) $(FFLAGS) -J$(MODDIR) -I$(MODDIR) -c $< -o $@

$(MODDIR)/fit_t_ctypes.o: fit_t_ctypes.f90 $(MODDIR)/kind.o $(MODDIR)/fit_density.o | $(MODDIR)
	$(FC) $(FFLAGS) -J$(MODDIR) -I$(MODDIR) -c $< -o $@

$(MODDIR)/fit_t_dof_ctypes.o: fit_t_dof_ctypes.f90 $(MODDIR)/kind.o | $(MODDIR)
	$(FC) $(FFLAGS) -J$(MODDIR) -I$(MODDIR) -c $< -o $@

run: $(TARGET)
	./$(TARGET)

run-sim: $(SIM_TARGET)
	./$(SIM_TARGET)

run-markov-normal: $(MARKOV_NORMAL_TARGET)
	./$(MARKOV_NORMAL_TARGET)

run-ar-mixture-errors: $(AR_MIXERR_TARGET)
	./$(AR_MIXERR_TARGET)

run-mixture: $(MIX_TARGET)
	./$(MIX_TARGET)

run-sim-mixture: $(SIM_MIX_TARGET)
	./$(SIM_MIX_TARGET)

run-normal-mixture: $(NORMAL_MIX_TARGET)
	./$(NORMAL_MIX_TARGET)

run-fit-density-test: $(FIT_DENSITY_TEST_TARGET)
	./$(FIT_DENSITY_TEST_TARGET)

run-fit-t: $(FIT_T_TARGET)
	./$(FIT_T_TARGET)

run-fit-t-ctypes: $(FIT_T_CTYPES_TARGET)
	python xfit_t_ctypes.py

run-fit-t-dof-ctypes: $(FIT_T_DOF_CTYPES_TARGET)
	python xfit_t_dof_ctypes.py

clean:
	del /Q "$(TARGET)" "$(SIM_TARGET)" "$(MARKOV_NORMAL_TARGET)" "$(AR_MIXERR_TARGET)" "$(MIX_TARGET)" "$(SIM_MIX_TARGET)" "$(NORMAL_MIX_TARGET)" "$(FIT_DENSITY_TEST_TARGET)" "$(FIT_T_TARGET)" "$(FIT_T_CTYPES_TARGET)" "$(FIT_T_DOF_CTYPES_TARGET)" 2>NUL || exit 0
	del /Q "$(MODDIR)\*.o" "$(MODDIR)\*.mod" "$(MODDIR)\*.mod0" 2>NUL || exit 0
