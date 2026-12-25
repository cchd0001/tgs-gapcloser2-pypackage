#ifndef TGS_GAP_CLOSER_NATIVE_STAGES_H
#define TGS_GAP_CLOSER_NATIVE_STAGES_H

#include <iosfwd>
#include <string>

namespace BGIQD { namespace NATIVE {
    void SplitScaffolds(const std::string &input, const std::string &prefix);
    void SelectCandidates(const std::string &reads, const std::string &paf,
                          const std::string &layout, const std::string &output,
                          int min_nread, int max_nread, int max_candidate, std::ostream *log);
    void FillGaps(const std::string &reads, const std::string &paf, const std::string &prefix,
                  int min_match, float min_idy, bool gap_size_check, std::ostream *log);
    void FillGapsTo(const std::string &reads, const std::string &paf, const std::string &assembly_prefix,
                    const std::string &updated_layout, int min_match, float min_idy,
                    bool gap_size_check, std::ostream *log);
    void GenerateScaffolds(const std::string &prefix, std::ostream *log);
    void GenerateScaffoldsTo(const std::string &assembly_prefix, const std::string &updated_layout,
                             const std::string &output_prefix, std::ostream *log);
}}
#endif
