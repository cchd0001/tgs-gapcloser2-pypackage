#ifndef TGS_GAP_CLOSER_LOAD_PAF_H
#define TGS_GAP_CLOSER_LOAD_PAF_H

#include "biocommon/paf/PAF.h"
#include <map>

namespace BGIQD {
    namespace LOG { class logger; }
    namespace PAF {
        typedef std::map<std::string, std::vector<PAF_Item>> Contig2ONTReads;
        typedef std::map<unsigned int, Contig2ONTReads> ContigAlignments;

        bool LoadContigAlignments(const std::string &path, int min_match, float min_idy,
                ContigAlignments &alignments, LOG::logger &logger);
    }
}

#endif
