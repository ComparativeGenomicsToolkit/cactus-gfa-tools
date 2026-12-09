CWD:=$(shell pwd)
CXX ?= g++

# Multithreading with OpenMP.
PARALLEL_FLAGS=-fopenmp -pthread
LIBS=-L$(CWD)

ifeq ($(shell uname -s),Darwin)
    # Our compiler might be clang that lacks -fopenmp support.
    # Sniff that
    ifeq ($(strip $(shell $(CXX) -fopenmp /dev/null -o/dev/null 2>&1 | grep fopenmp | wc -l)), 1)
        # The compiler complained about fopenmp instead of its nonsense input file.
        # We need to use the hard way of getting OpenMP not bundled with the compiler.

        # The compiler only needs to do the preprocessing
        PARALLEL_FLAGS = -Xpreprocessor -fopenmp -pthread

        ifeq ($(shell if [ -d /opt/local/lib/libomp ];then echo 1;else echo 0;fi), 1)
            # Use /opt/local/lib/libomp if present, because Macports installs libomp there.
            # Brew is supposed to put it somewhere the compiler can find it by default.
            LIBS += -L/opt/local/lib/libomp
            # And we need to find the includes. Homebrew puts them in the normal place
            # but Macports hides them in "libomp"
            PARALLEL_FLAGS += -I/opt/local/include/libomp
        endif

        # Homebrew's libomp is keg-only, so it is not on the default paths either
        HOMEBREW_LIBOMP := $(shell brew --prefix libomp 2>/dev/null)
        ifneq ($(HOMEBREW_LIBOMP),)
            ifeq ($(shell if [ -d $(HOMEBREW_LIBOMP)/lib ];then echo 1;else echo 0;fi), 1)
                LIBS += -L$(HOMEBREW_LIBOMP)/lib
                PARALLEL_FLAGS += -I$(HOMEBREW_LIBOMP)/include
            endif
        endif

        # We also need to link it
        LIBS += -lomp

    endif
endif

CXXFLAGS := -O3 -Werror=return-type -std=c++14 -ggdb -g -MMD -MP $(PARALLEL_FLAGS) $(CXXFLAGS)

LIB_FLAGS = $(LIBS)
INC_FLAGS = -I$(CWD)

all: mzgaf2paf gaf2paf pafcoverage rgfa-split paf2lastz rgfa2paf pafmask paf2stable gaf2unstable gaffilter rgfa-zip paf-unalign rgfa-bin

mzgaf2paf: mzgaf2paf.o mzgaf2paf_main.o
	$(CXX) $(INCLUDE_FLAGS) $(CXXFLAGS) $(CPPFLAGS) -o mzgaf2paf mzgaf2paf_main.o mzgaf2paf.o $(LIB_FLAGS)

mzgaf2paf_main.o:$(LIB_DEPS) mzgaf2paf_main.cpp mzgaf2paf.hpp mzgaf.hpp gafkluge.hpp
	$(CXX) $(INCLUDE_FLAGS) $(CXXFLAGS) $(CPPFLAGS) -c mzgaf2paf_main.cpp $(INC_FLAGS)

gaf2paf: gaf2paf_main.o gafkluge.hpp paf.hpp
	$(CXX) $(INCLUDE_FLAGS) $(CXXFLAGS) $(CPPFLAGS) -o gaf2paf gaf2paf_main.cpp $(INC_FLAGS) $(LIB_FLAGS)

mzgaf2paf.o:$(LIB_DEPS) mzgaf2paf.cpp mzgaf2paf.hpp mzgaf.hpp gafkluge.hpp
	$(CXX) $(INCLUDE_FLAGS) $(CXXFLAGS) $(CPPFLAGS) -c mzgaf2paf.cpp $(INC_FLAGS)

pafcoverage: pafcoverage.o pafcoverage_main.o
	$(CXX) $(INCLUDE_FLAGS) $(CXXFLAGS) $(CPPFLAGS) -o pafcoverage pafcoverage_main.o pafcoverage.o $(LIB_FLAGS)

pafcoverage_main.o:$(LIB_DEPS) pafcoverage_main.cpp pafcoverage.hpp paf.hpp
	$(CXX) $(INCLUDE_FLAGS) $(CXXFLAGS) $(CPPFLAGS) -c pafcoverage_main.cpp $(INC_FLAGS)

pafcoverage.o:$(LIB_DEPS) pafcoverage.cpp pafcoverage.hpp paf.hpp
	$(CXX) $(INCLUDE_FLAGS) $(CXXFLAGS) $(CPPFLAGS) -c pafcoverage.cpp $(INC_FLAGS)

rgfa-split: rgfa-split.o rgfa-split_main.o pafcoverage.o
	$(CXX) $(INCLUDE_FLAGS) $(CXXFLAGS) $(CPPFLAGS) -o rgfa-split rgfa-split_main.o rgfa-split.o pafcoverage.o $(LIB_FLAGS)

rgfa-split_main.o:$(LIB_DEPS) rgfa-split_main.cpp rgfa-split.hpp
	$(CXX) $(INCLUDE_FLAGS) $(CXXFLAGS) $(CPPFLAGS) -c rgfa-split_main.cpp $(INC_FLAGS)

rgfa-split.o:$(LIB_DEPS) rgfa-split.cpp rgfa-split.hpp gafkluge.hpp gfakluge.hpp pliib.hpp tinyfa.hpp pafcoverage.hpp paf.hpp
	$(CXX) $(INCLUDE_FLAGS) $(CXXFLAGS) $(CPPFLAGS) -c rgfa-split.cpp $(INC_FLAGS)

paf2lastz: paf2lastz.o paf2lastz_main.o
	$(CXX) $(INCLUDE_FLAGS) $(CXXFLAGS) $(CPPFLAGS) -o paf2lastz paf2lastz_main.o paf2lastz.o $(LIB_FLAGS)

paf2lastz_main.o:$(LIB_DEPS) paf2lastz_main.cpp paf2lastz.hpp paf2lastz.hpp
	$(CXX) $(INCLUDE_FLAGS) $(CXXFLAGS) $(CPPFLAGS) -c paf2lastz_main.cpp $(INC_FLAGS)

paf2lastz.o:$(LIB_DEPS) paf2lastz.cpp paf2lastz.hpp
	$(CXX) $(INCLUDE_FLAGS) $(CXXFLAGS) $(CPPFLAGS) -c paf2lastz.cpp $(INC_FLAGS)

rgfa2paf_main.o: rgfa2paf_main.cpp gfakluge.hpp pafcoverage.hpp paf.hpp
	$(CXX) $(INCLUDE_FLAGS) $(CXXFLAGS) $(CPPFLAGS) -c rgfa2paf_main.cpp $(INC_FLAGS)

rgfa2paf: rgfa2paf_main.o pafcoverage.o
	$(CXX) $(INCLUDE_FLAGS) $(CXXFLAGS) $(CPPFLAGS) -o rgfa2paf rgfa2paf_main.o pafcoverage.o $(LIB_FLAGS)

pafmask.o: pafmask.cpp rgfa-split.hpp pafcoverage.hpp paf.hpp pafmask.hpp
	$(CXX) $(INCLUDE_FLAGS) $(CXXFLAGS) $(CPPFLAGS) -c pafmask.cpp $(INC_FLAGS)

pafmask_main.o: pafmask_main.cpp rgfa-split.hpp pafcoverage.hpp paf.hpp pafmask.hpp
	$(CXX) $(INCLUDE_FLAGS) $(CXXFLAGS) $(CPPFLAGS) -c pafmask_main.cpp $(INC_FLAGS)

pafmask: pafmask_main.o pafmask.o rgfa-split.o pafcoverage.o
	$(CXX) $(INCLUDE_FLAGS) $(CXXFLAGS) $(CPPFLAGS) -o pafmask pafmask_main.o pafmask.o pafcoverage.o rgfa-split.o $(LIB_FLAGS)

paf2stable: paf2stable_main.o pafcoverage.o paf2stable.o
	$(CXX) $(INCLUDE_FLAGS) $(CXXFLAGS) $(CPPFLAGS) -o paf2stable paf2stable_main.o paf2stable.o pafcoverage.o $(LIB_FLAGS)

paf2stable.o:$(LIB_DEPS) paf2stable.cpp paf2stable.hpp pafcoverage.hpp paf.hpp
	$(CXX) $(INCLUDE_FLAGS) $(CXXFLAGS) $(CPPFLAGS) -c paf2stable.cpp $(INC_FLAGS)

paf2stable_main.o: paf2stable_main.cpp paf2stable.hpp pafcoverage.hpp paf.hpp
	$(CXX) $(INCLUDE_FLAGS) $(CXXFLAGS) $(CPPFLAGS) -c paf2stable_main.cpp $(INC_FLAGS)

gaf2unstable_main.o:gaf2unstable_main.cpp gafkluge.hpp gfakluge.hpp paf.hpp rgfa-split.hpp
	$(CXX) $(INCLUDE_FLAGS) $(CXXFLAGS) $(CPPFLAGS) -c gaf2unstable_main.cpp

gaf2unstable: gaf2unstable_main.o rgfa-split.o pafcoverage.o
	$(CXX) $(INCLUDE_FLAGS) $(CXXFLAGS) $(CPPFLAGS) -o gaf2unstable gaf2unstable_main.o rgfa-split.o $(INC_FLAGS) $(LIB_FLAGS)

gaffilter: gaffilter_main.o gafkluge.hpp paf.hpp IntervalTree.h
	$(CXX) $(INCLUDE_FLAGS) $(CXXFLAGS) $(CPPFLAGS) -o gaffilter gaffilter_main.cpp $(INC_FLAGS) $(LIB_FLAGS)

paf-unalign: paf-unalign_main.o unalign_rehome.o
	$(CXX) $(INCLUDE_FLAGS) $(CXXFLAGS) $(CPPFLAGS) -o paf-unalign paf-unalign_main.o unalign_rehome.o $(LDFLAGS) $(LIB_FLAGS)

paf-unalign_main.o: paf-unalign_main.cpp unalign_rehome.hpp pafcoverage.hpp paf.hpp
	$(CXX) $(INCLUDE_FLAGS) $(CXXFLAGS) $(CPPFLAGS) -c paf-unalign_main.cpp $(INC_FLAGS)

unalign_rehome.o: unalign_rehome.cpp unalign_rehome.hpp zip_common.hpp
	$(CXX) $(INCLUDE_FLAGS) $(CXXFLAGS) $(CPPFLAGS) -c unalign_rehome.cpp $(INC_FLAGS)

# rgfa-bin: warning-clean with -Wall -Wextra.
BIN_OBJS = rgfa-bin_main.o rgfa-bin.o

rgfa-bin: $(BIN_OBJS)
	$(CXX) $(CXXFLAGS) -o rgfa-bin $(BIN_OBJS) $(LDFLAGS) $(LIB_FLAGS)

$(BIN_OBJS): %.o: %.cpp
	$(CXX) $(CXXFLAGS) -Wall -Wextra $(CPPFLAGS) -c $< -o $@ $(INC_FLAGS)

-include $(BIN_OBJS:.o=.d)

# rgfa-zip: its objects build warning-clean with -Wall -Wextra.
ZIP_OBJS = rgfa-zip_main.o zip_graph.o zip_site.o zip_report.o zip_align.o zip_edit.o zip_alt.o zip_gaf.o
ZIP_WARN = -Wall -Wextra

rgfa-zip: $(ZIP_OBJS)
	$(CXX) $(CXXFLAGS) -o rgfa-zip $(ZIP_OBJS) $(LDFLAGS) $(LIB_FLAGS)

$(ZIP_OBJS): %.o: %.cpp
	$(CXX) $(CXXFLAGS) $(ZIP_WARN) $(CPPFLAGS) -c $< -o $@ $(INC_FLAGS)

-include $(ZIP_OBJS:.o=.d)

test : all paf2lastz_test pafmask_test
	cd test && prove -v test.t && prove -v gaf2paf.t && prove -v gaffilter.t && prove -v rgfa-zip.t && prove -v paf-unalign.t && prove -v rgfa-bin.t

paf2lastz_test: mapqTest scoreTest
	rm -f test/paf2lastz/out_mapq test/paf2lastz/out_score

mapqTest:
	./paf2lastz test/paf2lastz/evolver_rat.paf -q > test/paf2lastz/out_mapq
	diff test/paf2lastz/out_mapq test/paf2lastz/evolver_rat_mapq.cigar
	echo "OK"

scoreTest:
	./paf2lastz test/paf2lastz/evolver_rat.paf > test/paf2lastz/out_score
	diff test/paf2lastz/out_score test/paf2lastz/evolver_rat_score.cigar
	echo "OK"

pafmask_test:
	cd test && prove -v pafmask.t

clean:
	rm -rf mzgaf2paf main.o mzgaf2paf.o pafcoverage pafcoverage.o pafcoverage_main.o rgfa-split rgfa-split.o rgfa-split_main.o paf2lastz paf2lastz_main.o paf2lastz.o pafmask pafmask_main.o gaf2paf gaf2unstable gaffilter
	rm -f rgfa-zip $(ZIP_OBJS) $(ZIP_OBJS:.o=.d)
	rm -f paf-unalign paf-unalign.d paf-unalign_main.o paf-unalign_main.d unalign_rehome.o unalign_rehome.d
	rm -f rgfa-bin $(BIN_OBJS) $(BIN_OBJS:.o=.d)
