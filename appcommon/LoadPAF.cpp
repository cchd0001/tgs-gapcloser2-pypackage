#include "appcommon/LoadPAF.h"
#include "common/files/file_reader.h"
#include "common/freq/freq.h"
#include "common/log/log.h"
#include <iostream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <unordered_map>
#include <utility>

namespace BGIQD {
    namespace PAF {
        bool LoadContigAlignments(const std::string &path, int min_match, float min_idy,
                ContigAlignments &alignments, LOG::logger &logger)
        {
            LOG::timer timer(logger, "LoadPAF");
            std::unique_ptr<std::istream> input(FILES::FileReaderFactory::GenerateReaderFromFileName(path));
            if (!input) {
                std::cerr << path << ": failed to open PAF\n";
                return false;
            }

            std::string line;
            std::size_t line_no = 0;
            while (std::getline(*input, line)) {
                ++line_no;
                PAF_Item item;
                unsigned int contig;
                try {
                    item.InitFromString(line);
                    if (item.aligned_len < min_match || item.IDY() < min_idy) continue;
                    if (item.query_name.find_first_not_of("0123456789") != std::string::npos)
                        throw std::runtime_error("expected an unsigned numeric contig name in column 1");
                    const auto id = std::stoul(item.query_name);
                    if (id > std::numeric_limits<unsigned int>::max())
                        throw std::runtime_error("contig ID exceeds unsigned int range");
                    contig = static_cast<unsigned int>(id);
                } catch (const std::exception &error) {
                    std::cerr << path << ": line " << line_no << ": " << error.what() << '\n';
                    return false;
                }
                alignments[contig][item.target_name].push_back(std::move(item));
            }
            if (input->bad() || !input->eof()) {
                std::cerr << path << ": line " << line_no + 1 << ": failed to read PAF\n";
                return false;
            }

            FREQ::Freq<int> contig2read_num_freq;
            FREQ::Freq<int> contig2a_read_freq;
            FREQ::Freq<int> read2contig_freq;
            // Each read key appears once per contig here, so a count replaces
            // the second tree of per-read contig sets used by the old loader.
            std::unordered_map<std::string, std::size_t> read_counts;
            for (const auto &contig : alignments) {
                contig2read_num_freq.Touch(contig.second.size());
                for (const auto &read : contig.second) {
                    contig2a_read_freq.Touch(read.second.size());
                    ++read_counts[read.first];
                }
            }
            for (const auto &entry : read_counts)
                read2contig_freq.Touch(entry.second);
            logger << LOG::lstart() << ">the read2contig freq is \n"
                   << read2contig_freq.ToString() << LOG::lend();
            logger << LOG::lstart() << ">the contig2read_num_freq freq is \n"
                   << contig2read_num_freq.ToString() << LOG::lend();
            logger << LOG::lstart() << ">the contig2a_read_freq freq is \n"
                   << contig2a_read_freq.ToString() << LOG::lend();
            return true;
        }
    }
}
