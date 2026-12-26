
TARGET = NuHamil
INSTLDIR ?= $(HOME)/bin
EXEDIR ?= $(CURDIR)/exe
MODDIR = mod
OBJDIR = obj

NUHAMIL_DEPS_ROOT ?= /Users/mac/Desktop/opt_setup/opt
# NUHAMIL_DEPS_ROOT ?= /tns/hrz/opt_setup/opt
# NUHAMIL_DEPS_ROOT ?= /lustre/home/2101110124/opt_setup/opt

OPENMPI_ROOT ?= $(NUHAMIL_DEPS_ROOT)/openmpi
GSL_ROOT ?= $(NUHAMIL_DEPS_ROOT)/gsl
HDF5_ROOT ?= $(NUHAMIL_DEPS_ROOT)/hdf5
OPENBLAS_ROOT ?= $(NUHAMIL_DEPS_ROOT)/openblas
BOOST_ROOT ?= $(NUHAMIL_DEPS_ROOT)/boost

# Compiler and platform options.
FC = $(OPENMPI_ROOT)/bin/mpif90 -DMPI -DSPARC
CC = $(OPENMPI_ROOT)/bin/mpicc
FDEP = makedepf90
VERSION = hrz

GSL_INC = $(GSL_ROOT)/include
GSL_LIB = $(GSL_ROOT)/lib
HDF5_INC = $(HDF5_ROOT)/include
HDF5_LIB = $(HDF5_ROOT)/lib
OPENBLAS_INC = $(OPENBLAS_ROOT)/include
OPENBLAS_LIB = $(OPENBLAS_ROOT)/lib
BOOST_INC = $(BOOST_ROOT)/include
BOOST_LIB = $(BOOST_ROOT)/lib
OPENMPI_INC = $(OPENMPI_ROOT)/include
OPENMPI_LIB = $(OPENMPI_ROOT)/lib

MODOUT = -J$(MODDIR)
LINT = -fdefault-integer-8

FFLAGS = -O3 -fopenmp -march=native -ffree-line-length-0
FFLAGS += -I$(HDF5_INC) -I$(GSL_INC) -I$(OPENBLAS_INC) -I$(BOOST_INC)
FFLAGS += -DVERSION=\"$(VERSION)\"

CFLAGS = -O3 -march=native -I$(GSL_INC) -I$(HDF5_INC) -I$(OPENBLAS_INC) -I$(BOOST_INC)
DFLAGS =
FLINES = -ffree-line-length-0
FCHIRAL = $(FFLAGS)

LFLAGS = -L$(GSL_LIB) -L$(HDF5_LIB) -L$(OPENBLAS_LIB) -L$(BOOST_LIB) -L$(OPENMPI_LIB)
LFLAGS += -Wl,-rpath,$(GSL_LIB) -Wl,-rpath,$(HDF5_LIB) -Wl,-rpath,$(OPENBLAS_LIB)
LFLAGS += -Wl,-rpath,$(BOOST_LIB) -Wl,-rpath,$(OPENMPI_LIB)
LFLAGS += -lgsl -lz -lhdf5_fortran -lhdf5 -lopenblas -lm -ldl

# Source directories.
SRCDIR = src
SRCDIR_LinAlg = submodules/LinAlgf90/src
SRCDIR_spline = submodules/NdSpline/src
SRCDIR_AtHamil = submodules/AtHamil/src
SRCDIR_1Body = src/OneBody
SRCDIR_2Body = src/TwoBody
SRCDIR_3Body = src/ThreeBody
SRCDIR_ABody = src/ABody
DEPDIR = .

# Main sources.
SRCC := $(wildcard $(SRCDIR)/*.c)
SRCF77 := $(wildcard $(SRCDIR)/*.f)
SRCF90 := $(wildcard $(SRCDIR)/*.f90)
SRCF95 := $(wildcard $(SRCDIR)/*.F90)
OBJC := $(addprefix $(OBJDIR)/,$(patsubst %c,%o,$(notdir $(SRCC))))
OBJF77 := $(addprefix $(OBJDIR)/,$(patsubst %f,%o,$(notdir $(SRCF77))))
OBJF90 := $(addprefix $(OBJDIR)/,$(patsubst %f90,%o,$(notdir $(SRCF90))))
OBJF95 := $(addprefix $(OBJDIR)/,$(patsubst %F90,%o,$(notdir $(SRCF95))))
SRCS = $(SRCC) $(SRCF77) $(SRCF90) $(SRCF95)
OBJS = $(OBJC) $(OBJF77) $(OBJF90) $(OBJF95)

# LinAlgf90 sources.
SRCC_LinAlg := $(wildcard $(SRCDIR_LinAlg)/*.c)
SRCF77_LinAlg := $(wildcard $(SRCDIR_LinAlg)/*.f)
SRCF90_LinAlg := $(wildcard $(SRCDIR_LinAlg)/*.f90)
SRCF95_LinAlg := $(wildcard $(SRCDIR_LinAlg)/*.F90)
OBJC_LinAlg := $(addprefix $(OBJDIR)/,$(patsubst %c,%o,$(notdir $(SRCC_LinAlg))))
OBJF77_LinAlg := $(addprefix $(OBJDIR)/,$(patsubst %f,%o,$(notdir $(SRCF77_LinAlg))))
OBJF90_LinAlg := $(addprefix $(OBJDIR)/,$(patsubst %f90,%o,$(notdir $(SRCF90_LinAlg))))
OBJF95_LinAlg := $(addprefix $(OBJDIR)/,$(patsubst %F90,%o,$(notdir $(SRCF95_LinAlg))))
SRCS_LinAlg = $(SRCC_LinAlg) $(SRCF77_LinAlg) $(SRCF90_LinAlg) $(SRCF95_LinAlg)
OBJS_LinAlg = $(OBJC_LinAlg) $(OBJF77_LinAlg) $(OBJF90_LinAlg) $(OBJF95_LinAlg)

# NdSpline sources.
SRCF95_spline := $(wildcard $(SRCDIR_spline)/*.F90)
OBJF95_spline := $(addprefix $(OBJDIR)/,$(patsubst %F90,%o,$(notdir $(SRCF95_spline))))
SRCS_spline = $(SRCF95_spline)
OBJS_spline = $(OBJF95_spline)

# Optional AtHamil sources.
SRCF90_AtHamil := $(wildcard $(SRCDIR_AtHamil)/*.f90)
SRCF95_AtHamil := $(wildcard $(SRCDIR_AtHamil)/*.F90)
OBJF90_AtHamil := $(addprefix $(OBJDIR)/,$(patsubst %f90,%o,$(notdir $(SRCF90_AtHamil))))
OBJF95_AtHamil := $(addprefix $(OBJDIR)/,$(patsubst %F90,%o,$(notdir $(SRCF95_AtHamil))))
SRCS_AtHamil = $(SRCF90_AtHamil) $(SRCF95_AtHamil)
OBJS_AtHamil = $(OBJF90_AtHamil) $(OBJF95_AtHamil)

# One-body sources.
SRCF95_1Body := $(wildcard $(SRCDIR_1Body)/*.F90)
OBJF95_1Body := $(addprefix $(OBJDIR)/,$(patsubst %F90,%o,$(notdir $(SRCF95_1Body))))
SRCS_1Body = $(SRCF95_1Body)
OBJS_1Body = $(OBJF95_1Body)

# Two-body sources.
SRCC_2Body := $(wildcard $(SRCDIR_2Body)/*.c)
SRCF77_2Body := $(wildcard $(SRCDIR_2Body)/*.f)
SRCF90_2Body := $(wildcard $(SRCDIR_2Body)/*.f90)
SRCF95_2Body := $(wildcard $(SRCDIR_2Body)/*.F90)
OBJC_2Body := $(addprefix $(OBJDIR)/,$(patsubst %c,%o,$(notdir $(SRCC_2Body))))
OBJF77_2Body := $(addprefix $(OBJDIR)/,$(patsubst %f,%o,$(notdir $(SRCF77_2Body))))
OBJF90_2Body := $(addprefix $(OBJDIR)/,$(patsubst %f90,%o,$(notdir $(SRCF90_2Body))))
OBJF95_2Body := $(addprefix $(OBJDIR)/,$(patsubst %F90,%o,$(notdir $(SRCF95_2Body))))
SRCS_2Body = $(SRCC_2Body) $(SRCF77_2Body) $(SRCF90_2Body) $(SRCF95_2Body)
OBJS_2Body = $(OBJC_2Body) $(OBJF77_2Body) $(OBJF90_2Body) $(OBJF95_2Body)

# Three-body sources.
SRCC_3Body := $(wildcard $(SRCDIR_3Body)/*.c)
SRCF77_3Body := $(wildcard $(SRCDIR_3Body)/*.f)
SRCF90_3Body := $(wildcard $(SRCDIR_3Body)/*.f90)
SRCF95_3Body := $(wildcard $(SRCDIR_3Body)/*.F90)
OBJC_3Body := $(addprefix $(OBJDIR)/,$(patsubst %c,%o,$(notdir $(SRCC_3Body))))
OBJF77_3Body := $(addprefix $(OBJDIR)/,$(patsubst %f,%o,$(notdir $(SRCF77_3Body))))
OBJF90_3Body := $(addprefix $(OBJDIR)/,$(patsubst %f90,%o,$(notdir $(SRCF90_3Body))))
OBJF95_3Body := $(addprefix $(OBJDIR)/,$(patsubst %F90,%o,$(notdir $(SRCF95_3Body))))
SRCS_3Body = $(SRCC_3Body) $(SRCF77_3Body) $(SRCF90_3Body) $(SRCF95_3Body)
OBJS_3Body = $(OBJC_3Body) $(OBJF77_3Body) $(OBJF90_3Body) $(OBJF95_3Body)

# A-body sources.
SRCC_ABody := $(wildcard $(SRCDIR_ABody)/*.c)
SRCF77_ABody := $(wildcard $(SRCDIR_ABody)/*.f)
SRCF90_ABody := $(wildcard $(SRCDIR_ABody)/*.f90)
SRCF95_ABody := $(wildcard $(SRCDIR_ABody)/*.F90)
OBJC_ABody := $(addprefix $(OBJDIR)/,$(patsubst %c,%o,$(notdir $(SRCC_ABody))))
OBJF77_ABody := $(addprefix $(OBJDIR)/,$(patsubst %f,%o,$(notdir $(SRCF77_ABody))))
OBJF90_ABody := $(addprefix $(OBJDIR)/,$(patsubst %f90,%o,$(notdir $(SRCF90_ABody))))
OBJF95_ABody := $(addprefix $(OBJDIR)/,$(patsubst %F90,%o,$(notdir $(SRCF95_ABody))))
SRCS_ABody = $(SRCC_ABody) $(SRCF77_ABody) $(SRCF90_ABody) $(SRCF95_ABody)
OBJS_ABody = $(OBJC_ABody) $(OBJF77_ABody) $(OBJF90_ABody) $(OBJF95_ABody)


SRCS_ALL = $(SRCS) $(SRCS_LinAlg) $(SRCS_spline) $(SRCS_AtHamil) $(SRCS_1Body) $(SRCS_2Body) $(SRCS_3Body) $(SRCS_ABody)
OBJS_ALL = $(OBJS) $(OBJS_LinAlg) $(OBJS_spline) $(OBJS_AtHamil) $(OBJS_1Body) $(OBJS_2Body) $(OBJS_3Body) $(OBJS_ABody)
SRCS_DEP = $(filter-out src/dvode_f90_m.f90,$(SRCS_ALL))

.PHONY: all dirs dep install clean

all: dirs $(TARGET)

$(TARGET): $(OBJS_ALL) | dirs
	$(FC) $(FFLAGS) $(DFLAGS) -o $(TARGET).exe $^ $(LFLAGS)
	mv $(TARGET).exe $(EXEDIR)
	@printf "\n#####################################################################################\n"
	@printf "To complete the installation, please do 'make install'.\n"
	@printf "#####################################################################################\n"

$(OBJS_ALL): | dirs

$(OBJDIR)/dvode_f90_m.o: $(SRCDIR)/dvode_f90_m.f90
	$(FC) $(FFLAGS) $(LINT) $(MODOUT) -o $@ -c $<

$(OBJDIR)/Renormalization.o: $(SRCDIR)/Renormalization.F90
	$(FC) $(FFLAGS) $(LINT) $(MODOUT) -o $@ -c $<

$(OBJDIR)/NNNFFromFile.o: $(SRCDIR_3Body)/NNNFFromFile.F90
	$(FC) $(FFLAGS) $(DFLAGS) $(MODOUT) -o $@ -c $<

$(OBJDIR)/chiral-twobody-potentials.o: $(SRCDIR_2Body)/chiral-twobody-potentials.f90
	$(FC) $(FCHIRAL) $(FLINES) $(DFLAGS) $(MODOUT) -o $@ -c $<

$(OBJDIR)/%.o: $(SRCDIR)/%.c
	$(CC) $(CFLAGS) -o $@ -c $<
$(OBJDIR)/%.o: $(SRCDIR)/%.f
	$(FC) $(FFLAGS) $(MODOUT) -o $@ -c $<
$(OBJDIR)/%.o: $(SRCDIR)/%.f90
	$(FC) $(FFLAGS) $(DFLAGS) $(MODOUT) -o $@ -c $<
$(OBJDIR)/%.o: $(SRCDIR)/%.F90
	$(FC) $(FFLAGS) $(DFLAGS) $(MODOUT) -o $@ -c $<

$(OBJDIR)/%.o: $(SRCDIR_LinAlg)/%.c
	$(CC) $(CFLAGS) -o $@ -c $<
$(OBJDIR)/%.o: $(SRCDIR_LinAlg)/%.f
	$(FC) $(FFLAGS) $(MODOUT) -o $@ -c $<
$(OBJDIR)/%.o: $(SRCDIR_LinAlg)/%.f90
	$(FC) $(FFLAGS) $(DFLAGS) $(MODOUT) -o $@ -c $<
$(OBJDIR)/%.o: $(SRCDIR_LinAlg)/%.F90
	$(FC) $(FFLAGS) $(DFLAGS) $(MODOUT) -o $@ -c $<

$(OBJDIR)/%.o: $(SRCDIR_spline)/%.F90
	$(FC) $(FFLAGS) $(DFLAGS) $(MODOUT) -o $@ -c $<

$(OBJDIR)/%.o: $(SRCDIR_AtHamil)/%.f90
	$(FC) $(FFLAGS) $(DFLAGS) $(MODOUT) -o $@ -c $<
$(OBJDIR)/%.o: $(SRCDIR_AtHamil)/%.F90
	$(FC) $(FFLAGS) $(DFLAGS) $(MODOUT) -o $@ -c $<

$(OBJDIR)/%.o: $(SRCDIR_1Body)/%.F90
	$(FC) $(FFLAGS) $(DFLAGS) $(MODOUT) -o $@ -c $<

$(OBJDIR)/%.o: $(SRCDIR_2Body)/%.c
	$(CC) $(CFLAGS) -o $@ -c $<
$(OBJDIR)/%.o: $(SRCDIR_2Body)/%.f
	$(FC) $(FFLAGS) $(MODOUT) -o $@ -c $<
$(OBJDIR)/%.o: $(SRCDIR_2Body)/%.f90
	$(FC) $(FFLAGS) $(DFLAGS) $(MODOUT) -o $@ -c $<
$(OBJDIR)/%.o: $(SRCDIR_2Body)/%.F90
	$(FC) $(FFLAGS) $(DFLAGS) $(MODOUT) -o $@ -c $<

$(OBJDIR)/%.o: $(SRCDIR_3Body)/%.c
	$(CC) $(CFLAGS) -o $@ -c $<
$(OBJDIR)/%.o: $(SRCDIR_3Body)/%.f
	$(FC) $(FFLAGS) $(MODOUT) -o $@ -c $<
$(OBJDIR)/%.o: $(SRCDIR_3Body)/%.f90
	$(FC) $(FFLAGS) $(DFLAGS) $(MODOUT) -o $@ -c $<
$(OBJDIR)/%.o: $(SRCDIR_3Body)/%.F90
	$(FC) $(FFLAGS) $(DFLAGS) $(MODOUT) -o $@ -c $<

$(OBJDIR)/%.o: $(SRCDIR_ABody)/%.c
	$(CC) $(CFLAGS) -o $@ -c $<
$(OBJDIR)/%.o: $(SRCDIR_ABody)/%.f
	$(FC) $(FFLAGS) $(MODOUT) -o $@ -c $<
$(OBJDIR)/%.o: $(SRCDIR_ABody)/%.f90
	$(FC) $(FFLAGS) $(DFLAGS) $(MODOUT) -o $@ -c $<
$(OBJDIR)/%.o: $(SRCDIR_ABody)/%.F90
	$(FC) $(FFLAGS) $(DFLAGS) $(MODOUT) -o $@ -c $<

dep:
	$(FDEP) $(SRCS_DEP) -b $(OBJDIR)/ > $(DEPDIR)/makefile.d

dirs:
	@if test -d $(OBJDIR); then : ; else mkdir $(OBJDIR); fi
	@if test -d $(MODDIR); then : ; else mkdir $(MODDIR); fi
	@if test -d $(EXEDIR); then : ; else mkdir -p $(EXEDIR); fi
	@if test -d $(INSTLDIR); then : ; else mkdir -p $(INSTLDIR); fi

install:
	ln -sf $(EXEDIR)/$(TARGET).exe $(INSTLDIR)
	@printf "\n####################################################################\n"
	@printf "Executable linked at $(INSTLDIR)/$(TARGET).exe\n"
	@printf "####################################################################\n"

clean:
	rm -rf $(OBJDIR)
	rm -rf $(MODDIR)
	if [ -f $(EXEDIR)/$(TARGET).exe ]; then rm -f $(EXEDIR)/$(TARGET).exe; fi

-include $(wildcard $(DEPDIR)/*.d)
-include $(wildcard $(DEPDIR)/makefile.d)

$(OBJDIR)/TMTransformManager.o: $(SRCDIR_3Body)/TMTransFunctions.inc
# All precision variants include the same implementation.
three_templates := ThreeBodyLabFile ThreeBodyLabOpsIso ThreeBodyNO2BIsospin \
  ThreeBodyTensorNO2BIsospin ThreeBodyTransCoefIsoMon ThreeBodyTransCoefIsoNO2B \
  ThreeBodyTransCoefIsospin ThreeBodyVMonIso
$(foreach tpl,$(three_templates),$(eval $(addprefix $(OBJDIR)/$(tpl),Single.o Half.o Double.o): $(SRCDIR_3Body)/$(tpl).inc))
$(OBJDIR)/TwoBodyRelOpsMesh.o: $(SRCDIR_2Body)/include/block_for_rel_op_mesh.inc $(SRCDIR_2Body)/include/block_for_rel_op_mesh_channel.inc
$(OBJDIR)/TwoBodyRelOpsMeshIso.o: $(SRCDIR_2Body)/include/block_for_rel_op_mesh_iso.inc $(SRCDIR_2Body)/include/block_for_rel_op_mesh_channel_iso.inc
$(OBJDIR)/MPIFunction.o: src/mpi_transfer.inc
