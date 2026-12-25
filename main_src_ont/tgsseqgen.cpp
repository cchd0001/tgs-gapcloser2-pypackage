#include "appcommon/NativeStages.h"
#include "common/log/log.h"
#include "common/log/logfilter.h"
#include "common/files/file_reader.h"

#include "biocommon/fasta/fasta.h"
#include "biocommon/seq/tool_func.h"

#include "appcommon/fileName.h"
#include "appcommon/ScaffInfo.h"

#ifndef TGS_NO_STAGE_MAIN
#include "common/args/argsparser.h"
#endif

#include <algorithm>
#include <stdexcept>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <utility>

namespace {

[[noreturn]] void FileError(const char *action, const std::string &path)
{
    throw std::runtime_error(std::string("failed to ") + action + ' ' + path);
}

void CloseOutput(std::ofstream &out, const std::string &path)
{
    out.close();
    if (!out)
        FileError("write or close", path);
}

class WrappedFastaLine
{
public:
    explicit WrappedFastaLine(std::ostream &out) : out(out) {}

    void Write(const char *data, std::size_t size)
    {
        while (size > 0 && out)
        {
            const auto chunk = std::min(size, width - column);
            out.write(data, static_cast<std::streamsize>(chunk));
            data += chunk;
            size -= chunk;
            column += chunk;
            if (column == width)
            {
                out.put('\n');
                column = 0;
            }
        }
    }

    void WriteNs(std::size_t size)
    {
        static const std::string ns(width, 'N');
        while (size > 0 && out)
        {
            const auto chunk = std::min(size, ns.size());
            Write(ns.data(), chunk);
            size -= chunk;
        }
    }

    void Finish()
    {
        if (column != 0)
            out.put('\n');
    }

private:
    static constexpr std::size_t width = 100;
    std::ostream &out;
    std::size_t column = 0;
};

struct AppConfig
{
    BGIQD::SOAP2::FileNames fNames;
    BGIQD::SOAP2::FileNames output_names;
    std::string updated_layout;
    BGIQD::stLFR::ScaffInfoHelper scaff_helper;

    using ContigDetail = BGIQD::stLFR::ContigDetail;
    using ScaffInfo = BGIQD::stLFR::ScaffInfo;
    using ContigFasta = BGIQD::FASTA::Fasta<BGIQD::FASTA::SOAP2ContigHead>;
    using Reader = BGIQD::FASTA::FastaReader<ContigFasta>;
    using NameIndex = std::map<std::string, const ScaffInfo *>;

    std::map<unsigned int, std::string> contigs;
    std::map<long, std::string> name_map;

    void LoadScaffInfos()
    {
        const auto &path = updated_layout;
        std::unique_ptr<std::istream> in(BGIQD::FILES::FileReaderFactory::GenerateReaderFromFileName(path));
        if (!in)
            FileError("open", path);
        scaff_helper.LoadAllScaff(*in);
    }

    void LoadContigs()
    {
        const auto path = fNames.contig();
        std::unique_ptr<std::istream> in(BGIQD::FILES::FileReaderFactory::GenerateReaderFromFileName(path));
        if (!in)
            FileError("open", path);

        ContigFasta tmp;
        while (Reader::LoadNextFasta(*in, tmp))
        {
            const auto id = tmp.head.contigId;
            contigs[id] = std::move(tmp.seq.atcgs);
        }
        // Exhaustion may set eofbit and failbit; badbit is always an error.
        if (in->bad() || !in->eof())
            FileError("read", path);
    }

    void LoadNameMap()
    {
        const auto path = fNames.name_map();
        std::unique_ptr<std::istream> in(BGIQD::FILES::FileReaderFactory::GenerateReaderFromFileName(path));
        if (!in)
            FileError("open", path);

        std::string line;
        while (std::getline(*in, line))
        {
            long id;
            std::string name;
            std::istringstream fields(line);
            if (!(fields >> id >> name) || id <= 0 || !name_map.emplace(id, std::move(name)).second)
                throw std::runtime_error("invalid or duplicate ID in " + path);
        }
        if (in->bad() || !in->eof())
            FileError("read", path);
    }

    std::string ScaffoldName(int id) const
    {
        const auto entry = name_map.find(id);
        return entry == name_map.end() ? "scaffold_" + std::to_string(id) : entry->second;
    }

    struct Segment
    {
        const std::string &bases;
        const std::string *fill;
        int prev_n;
        std::size_t source_size;
    };

    Segment DescribeSegment(const ContigDetail &detail) const
    {
        const auto &bases = contigs.at(detail.contig_id);
        const auto prev = detail.extra.find(ContigDetail::PREV_N);
        const int prev_n = prev == detail.extra.end() ? 0 : std::max(0, std::stoi(prev->second));
        std::size_t source_size = bases.size() + prev_n;
        const std::string *fill = nullptr;
        if (detail.gap_size < 0)
        {
            // Trim the tail of the oriented sequence, including PREV_N if necessary.
            const auto trim = static_cast<std::size_t>(-static_cast<std::int64_t>(detail.gap_size));
            source_size = trim < source_size ? source_size - trim : 0;
        }
        else if (detail.gap_size > 0)
        {
            const auto it = detail.extra.find(ContigDetail::ONT_FILL);
            if (it != detail.extra.end())
            {
                fill = &it->second;
                if (fill->size() != static_cast<std::size_t>(detail.gap_size))
                    throw std::runtime_error("fill length does not match gap size for contig " + std::to_string(detail.contig_id));
            }
        }
        // A zero retained source suppresses the entire record, including any gap.
        return Segment{bases, fill, prev_n, source_size};
    }

    void PrintScaffSeqs() const
    {
        const auto path = output_names.scaff_seqs();
        std::ofstream out(path.c_str());
        if (!out)
            FileError("open", path);

        for (const auto &entry : scaff_helper.all_scaff)
        {
            out << '>' << ScaffoldName(entry.first) << '\n';
            WrappedFastaLine line(out);
            for (const auto &detail : entry.second.a_scaff)
            {
                if (!out)
                    break;
                const auto segment = DescribeSegment(detail);
                if (segment.source_size == 0)
                    continue;

                const auto prefix = std::min(segment.source_size, static_cast<std::size_t>(segment.prev_n));
                line.WriteNs(prefix);
                const auto retained = segment.source_size - prefix;
                if (retained > 0)
                {
                    if (detail.orientation)
                        line.Write(segment.bases.data(), retained);
                    else
                    {
                        const auto reverse = BGIQD::SEQ::seqCompleteReverse(segment.bases);
                        line.Write(reverse.data(), retained);
                    }
                }
                if (segment.fill)
                    line.Write(segment.fill->data(), segment.fill->size());
                else if (detail.gap_size > 0)
                    line.WriteNs(static_cast<std::size_t>(detail.gap_size));
            }
            line.Finish();
            if (!out)
                break;
        }
        CloseOutput(out, path);
    }

    void PrintDetails(const NameIndex &by_name) const
    {
        const auto path = output_names.gap_fill_detail();
        std::ofstream out(path.c_str());
        if (!out)
            FileError("open", path);

        for (const auto &entry : by_name)
        {
            out << '>' << entry.first << '\n';
            std::int64_t now_start = 1;
            for (const auto &detail : entry.second->a_scaff)
            {
                if (!out)
                    break;
                const auto segment = DescribeSegment(detail);
                if (segment.source_size == 0)
                    continue;

                // Legacy S coordinates are 1-based inclusive scaffold coordinates,
                // not contig offsets: PREV_N shifts the start back, and the end
                // spans the retained source after trimming, excluding any N/F gap.
                const auto length = static_cast<std::int64_t>(segment.source_size);
                const auto old_start = static_cast<std::int64_t>(detail.start_pos) - segment.prev_n;
                if (old_start <= 0)
                    throw std::runtime_error("invalid source position for contig " + std::to_string(detail.contig_id));
                const auto now_end = now_start + length - 1;
                out << now_start << '\t' << now_end << "\tS\t"
                    << old_start << '\t' << old_start + length - 1 << "\t\n";
                now_start = now_end + 1;
                if (detail.gap_size > 0)
                {
                    const auto gap_end = now_start + detail.gap_size - 1;
                    out << now_start << '\t' << gap_end << '\t' << (segment.fill ? 'F' : 'N') << '\n';
                    now_start = gap_end + 1;
                }
            }
            if (!out)
                break;
        }
        CloseOutput(out, path);
    }

    void WriteOutputs() const
    {
        // Only names and pointers are indexed. The name-ordered pass computes
        // lengths from the input, without rebuilding or retaining sequence text.
        NameIndex by_name;
        for (const auto &entry : scaff_helper.all_scaff)
        {
            const auto inserted = by_name.emplace(ScaffoldName(entry.first), &entry.second);
            if (!inserted.second)
                throw std::runtime_error("duplicate scaffold name: " + inserted.first->first);
        }
        PrintScaffSeqs();
        PrintDetails(by_name);
    }
};

} // namespace

void BGIQD::NATIVE::GenerateScaffolds(const std::string &prefix, std::ostream *log)
{
    BGIQD::SOAP2::FileNames names;
    names.Init(prefix);
    GenerateScaffoldsTo(prefix, names.updated_scaff_infos(), prefix, log);
}

void BGIQD::NATIVE::GenerateScaffoldsTo(const std::string &assembly_prefix, const std::string &updated_layout,
                                       const std::string &output_prefix, std::ostream *log)
{
    AppConfig config;
    config.fNames.Init(assembly_prefix);
    config.output_names.Init(output_prefix);
    config.updated_layout = updated_layout;
    BGIQD::LOG::logger logger;
    BGIQD::LOG::logfilter::singleton().get("TGSSeqGen", BGIQD::LOG::loglevel::INFO, logger, log);
    BGIQD::LOG::timer timer(logger, "TGSSeqGen");

    config.LoadScaffInfos();
    config.LoadContigs();
    config.LoadNameMap();
    config.WriteOutputs();
}

#ifndef TGS_NO_STAGE_MAIN
int main(int argc, char **argv)
{
    START_PARSE_ARGS
        DEFINE_ARG_REQUIRED(std::string, prefix, "prefix of files.\n\
                                            Input\n\
                                                    xxx.contig\n\
                                                    xxx.updated_scaff_infos\n\
                                                    xxx.name_map\n\
                                            Output\n\
                                                    xxx.scaff_seqs\n\
                                                    xxx.gap_fill_detail");
    END_PARSE_ARGS;

    try {
        BGIQD::NATIVE::GenerateScaffolds(prefix.to_string(), nullptr);
    } catch (const std::exception &error) {
        std::cerr << "tgsseqgen: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
#endif
