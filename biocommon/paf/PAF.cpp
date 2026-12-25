#include "biocommon/paf/PAF.h"

#include "common/string/stringtools.h"
#include <istream>
#include <limits>
#include <ostream>
#include <stdexcept>
#include <vector>

namespace BGIQD {
    namespace PAF {
        namespace {
            const std::size_t mandatory_fields = 12;

            void SplitFields(const std::string &line, std::vector<std::string> &fields)
            {
                if (line.find('\t') == std::string::npos) {
                    // Keep accepting legacy space-separated records.
                    fields = BGIQD::STRING::split(line);
                    return;
                }
                std::size_t size = line.size();
                if (size && line[size - 1] == '\r') --size;
                fields.clear();
                std::size_t start = 0;
                for (std::size_t end = line.find('\t'); end != std::string::npos;
                        end = line.find('\t', start)) {
                    fields.push_back(line.substr(start, end - start));
                    start = end + 1;
                }
                fields.push_back(line.substr(start, size - start));
                while (fields.size() > mandatory_fields && fields.back().empty()) fields.pop_back();
            }

            int Number(const std::vector<std::string> &fields, std::size_t index)
            {
                const auto &field = fields[index];
                const int max = std::numeric_limits<int>::max();
                int result = 0;
                if (!field.empty()) {
                    for (char digit : field) {
                        if (digit < '0' || digit > '9' || result > (max - (digit - '0')) / 10)
                            throw std::runtime_error("invalid integer in PAF column " + std::to_string(index + 1));
                        result = result * 10 + (digit - '0');
                    }
                    return result;
                }
                throw std::runtime_error("missing integer in PAF column " + std::to_string(index + 1));
            }

            void ParseMandatory(const std::vector<std::string> &fields, PAF_Item &item)
            {
                if (fields.size() < mandatory_fields)
                    throw std::runtime_error("expected at least 12 PAF columns");
                if (fields[0].empty() || fields[5].empty()
                        || fields[0].find_first_of(" \r") != std::string::npos
                        || fields[5].find_first_of(" \r") != std::string::npos)
                    throw std::runtime_error("invalid query or target name");
                if (fields[4] != "+" && fields[4] != "-")
                    throw std::runtime_error("invalid PAF strand in column 5");
                item.query_name = fields[0];
                item.query_len = Number(fields, 1);
                item.query_start = Number(fields, 2);
                item.query_end = Number(fields, 3);
                item.query_char = fields[4][0];
                item.target_name = fields[5];
                item.target_len = Number(fields, 6);
                item.target_start = Number(fields, 7);
                item.target_end = Number(fields, 8);
                item.match_len = Number(fields, 9);
                item.aligned_len = Number(fields, 10);
                item.quality = Number(fields, 11);
                if (item.query_start > item.query_end || item.query_end > item.query_len
                        || item.target_start > item.target_end || item.target_end > item.target_len)
                    throw std::runtime_error("invalid PAF coordinate range");
                if (item.aligned_len == 0 || item.match_len > item.aligned_len)
                    throw std::runtime_error("invalid PAF match or alignment length");
                if (item.quality > 255)
                    throw std::runtime_error("invalid PAF mapping quality");
            }

            bool IsTag(const std::string &tag)
            {
                return tag.size() >= 5 && tag[2] == ':' && tag[4] == ':';
            }

            bool IsUnmapped(const std::vector<std::string> &fields)
            {
                // minimap2 --paf-no-hit emits a sentinel, never a gap candidate.
                if (fields.size() < mandatory_fields || fields[4] != "*" || fields[5] != "*")
                    return false;
                if (fields[0].empty()) throw std::runtime_error("missing query name in unmapped PAF row");
                (void)Number(fields, 1);
                for (const auto index : {2u, 3u, 6u, 7u, 8u, 9u, 10u, 11u}) {
                    if (Number(fields, index) != 0)
                        throw std::runtime_error("invalid unmapped PAF row");
                }
                return true;
            }

            std::runtime_error AtLine(std::size_t line_no, const std::string &message)
            {
                return std::runtime_error("line " + std::to_string(line_no) + ": " + message);
            }
        }

        void PAF_Item::InitFromString(const std::string &line)
        {
            std::vector<std::string> fields;
            SplitFields(line, fields);
            ParseMandatory(fields, *this);
            details.infos.clear();
            md_data.total_same = 0;
            for (std::size_t i = mandatory_fields; i < fields.size(); ++i) {
                const auto &tag = fields[i];
                if (!IsTag(tag)) continue; // minimap2 -y may append a free-form read comment.
                if (tag.compare(0, 2, "cg") == 0) details.InitFromStr(tag.substr(5));
                if (tag.compare(0, 2, "MD") == 0) md_data.InitFromStr(tag.substr(5));
            }
        }

        void Prepare(std::istream &input, std::ostream &output)
        {
            const std::size_t swapped[] = {5, 6, 7, 8, 4, 0, 1, 2, 3};
            std::vector<std::string> fields;
            std::string line;
            PAF_Item item;
            std::size_t line_no = 0;
            while (std::getline(input, line)) {
                ++line_no;
                try {
                    SplitFields(line, fields);
                    if (IsUnmapped(fields)) continue;
                    ParseMandatory(fields, item);
                } catch (const std::runtime_error &error) {
                    throw AtLine(line_no, error.what());
                }
                // The old awk filter uses contig START in both clauses, not END.
                if (item.target_start >= 100000 && item.target_len - item.target_start >= 100000)
                    continue;
                for (std::size_t i = 0; i < 9; ++i) {
                    if (i != 0) output << '\t';
                    output << fields[swapped[i]];
                }
                // Copy columns 10 onward literally, including cg/cs/MD. This is
                // not a semantic inversion and must not be used as one.
                for (std::size_t i = 9; i < fields.size(); ++i) output << '\t' << fields[i];
                output << '\n';
                if (!output) throw AtLine(line_no, "failed to write PAF");
            }
            if (input.bad() || !input.eof()) throw AtLine(line_no + 1, "failed to read PAF");
            output.flush();
            if (!output) throw AtLine(line_no, "failed to flush PAF output");
        }

        PAF_Item PAF_Item::Flatten() const 
        {
            PAF_Item  ret = *this ;
            ret.query_start = 0 ;
            ret.query_end = query_len -1 ;
            if( query_char == '+' )
            {
                ret.target_start = target_start - ( query_start  - 1 ) ; /*1base*/
                //ret.target_end =  ret.target_start + query_len -1; /*1base*/
                ret.target_end = target_end + ( query_len - query_end );
            }
            else
            {
                ret.target_end = target_end + ( query_start - 1 ); /*1base*/
                //ret.target_start = ret.target_end - query_len +1 ;/*1base*/          
                ret.target_start = target_start - ( query_len - query_end ) ;
            }
            // ret.len_query_match = ?
            // ret.len_target_match = ?
            return ret ;
        }
    }
}
