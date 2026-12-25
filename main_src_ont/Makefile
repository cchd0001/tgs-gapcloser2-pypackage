.PHONY: all clean bin tgsgapcloser tgsgapcandidate tgsseqsplit tgsseqgen tgspaf

CXX ?= g++
CPPFLAGS += -I../
CXXFLAGS += -std=c++11 -no-pie

bin_dir = ../tgsgapcloserbin
jobs = tgsgapcloser tgsgapcandidate tgsseqsplit tgsseqgen tgspaf
programs = $(addprefix $(bin_dir)/,$(jobs))

paf_o = ../biocommon/paf/PAF.o \
        ../biocommon/align_common/align_result.o \
        ../common/string/stringtools.o

source_o = ../common/files/file_reader.o \
           ../biocommon/sam_bam/sam_parser.o \
           ../biocommon/pair/pair_sam_parser.o \
           ../biocommon/fasta/fasta.o \
           ../biocommon/fastq/fastq.o \
           ../biocommon/seq/seq.o \
           $(paf_o) \
           ../common/files/file_writer.o \
           ../common/files/gzstream.o \
           ../common/log/log.o \
           ../common/log/logfilter.o \
           ../common/time/timetools.o \
           ../appcommon/contigPairInfo.o \
           ../appcommon/ScaffInfo.o \
           ../appcommon/ONT2Gap.o \
           ../common/args/argsparser.o

loader_o = ../appcommon/LoadPAF.o
objects = $(source_o) $(loader_o) $(addsuffix .o,$(jobs))

all: $(programs)
bin: all

$(jobs): %: $(bin_dir)/%

$(bin_dir):
	mkdir -p $@

%.o: %.cpp
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -g -MMD -MP -c $< -o $@

$(bin_dir)/tgsgapcloser: tgsgapcloser.o $(loader_o) $(source_o) ../minimap2/libminimap2.a | $(bin_dir)
	$(CXX) $(CXXFLAGS) $(LDFLAGS) $^ -lz -lpthread -lm $(LDLIBS) -o $@

$(bin_dir)/tgsgapcandidate: tgsgapcandidate.o $(loader_o) $(source_o) | $(bin_dir)
	$(CXX) $(CXXFLAGS) $(LDFLAGS) $^ -lz -lpthread $(LDLIBS) -o $@

$(bin_dir)/tgsseqsplit: tgsseqsplit.o $(source_o) | $(bin_dir)
	$(CXX) $(CXXFLAGS) $(LDFLAGS) $^ -lz -lpthread $(LDLIBS) -o $@

$(bin_dir)/tgsseqgen: tgsseqgen.o $(source_o) | $(bin_dir)
	$(CXX) $(CXXFLAGS) $(LDFLAGS) $^ -lz -lpthread $(LDLIBS) -o $@

$(bin_dir)/tgspaf: tgspaf.o $(paf_o) | $(bin_dir)
	$(CXX) $(CXXFLAGS) $(LDFLAGS) $^ $(LDLIBS) -o $@

clean:
	rm -f $(objects) $(objects:.o=.d) $(programs)

-include $(objects:.o=.d)
