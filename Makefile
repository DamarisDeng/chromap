CXX=g++
CXXFLAGS=-std=c++11 -Wall -O3 -fopenmp -msse4.1
LDFLAGS=-lm -lz

cpp_source=io/sequence_batch.cc indexing/index.cc seeding/minimizer_generator.cc \
           mapping/candidate_processor.cc mapping/alignment.cc \
           preprocessing/feature_barcode_matrix.cc third_party/ksw.cc \
           mapping/draft_mapping_generator.cc mapping/mapping_generator.cc \
           io/mapping_writer.cc chromap.cc chromap_driver.cc
src_dir=src
include_dirs=$(src_dir) $(addprefix $(src_dir)/,seeding indexing mapping io preprocessing third_party)
includes=$(addprefix -iquote,$(include_dirs))

# Plain make retains the original executable and object paths. Configured
# builds can coexist, even when switching the same config between schemes.
ifdef CONFIG
include $(CONFIG)
endif

ifneq ($(strip $(CONFIG) $(MINIMIZER)),)
ifeq ($(MINIMIZER),lexico)
minimizer_flags=-DCHROMAP_MINIMIZER_LEXICO
else ifneq ($(MINIMIZER),original)
$(error Expected MINIMIZER = original or lexico, got '$(MINIMIZER)')
endif
objs_dir=objs_$(MINIMIZER)
exec=chromap-$(MINIMIZER)
else
objs_dir=objs
exec=chromap
endif
objs+=$(patsubst %.cc,$(objs_dir)/%.o,$(cpp_source))

ifneq ($(asan),)
	CXXFLAGS+=-fsanitize=address -g
	LDFLAGS+=-fsanitize=address -ldl -g
endif

all: $(exec)

$(exec): $(objs)
	$(CXX) $(CXXFLAGS) $(objs) -o $(exec) $(LDFLAGS)

$(objs_dir)/%.o: $(src_dir)/%.cc Makefile $(CONFIG)
	@mkdir -p $(@D)
	$(CXX) $(CPPFLAGS) $(minimizer_flags) $(includes) $(CXXFLAGS) -MMD -MP -c $< -o $@

-include $(objs:.o=.d)

.PHONY: all clean
clean:
	-rm -rf $(exec) $(objs_dir)
