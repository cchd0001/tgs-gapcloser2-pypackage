#include "appcommon/NativeStages.h"
#include "biocommon/fasta/fasta.h"
#include "appcommon/ScaffInfo.h"
#include "appcommon/fileName.h"
#include "common/files/file_reader.h"

#ifndef TGS_NO_STAGE_MAIN
#include "common/args/argsparser.h"
#endif

#include <algorithm>
#include <fstream>
#include <iostream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>

namespace {
    using Scaffold = BGIQD::FASTA::Fasta<BGIQD::FASTA::Id_Desc_Head>;
    using Reader = BGIQD::FASTA::FastaReader<Scaffold>;
    using BGIQD::stLFR::ContigDetail;

    bool IsGap(char base)
    {
        return base == 'N' || base == 'n';
    }

    std::size_t EndOfRun(const std::string &sequence, std::size_t begin, bool gap)
    {
        while (begin < sequence.size() && IsGap(sequence[begin]) == gap)
            ++begin;
        return begin;
    }

    void WriteContig(std::ostream &out, unsigned int id, const std::string &sequence,
                     std::size_t begin, std::size_t end)
    {
        out << '>' << id << " length " << end - begin << " cvg_1_tip_0\n";
        const std::size_t width = 100;
        while (begin < end) {
            const auto length = std::min(width, end - begin);
            out.write(sequence.data() + begin, static_cast<std::streamsize>(length)).put('\n');
            begin += length;
        }
    }

    void WriteScaffold(const Scaffold &scaffold, int scaffold_id, unsigned int &contig_id,
                       std::ostream &contigs, std::ostream &info, std::ostream &names)
    {
        const auto &sequence = scaffold.seq.atcgs;
        if (scaffold.head.Id.empty())
            throw std::runtime_error("empty scaffold ID at record " + std::to_string(scaffold_id));
        // Coordinates in the scaffold format are signed, 1-based integers.
        if (sequence.size() >= static_cast<std::size_t>(std::numeric_limits<int>::max()))
            throw std::runtime_error("scaffold too long for contig coordinates: " + scaffold.head.Id);
        names << scaffold_id << '\t' << scaffold.head.Id << '\n';
        info << ">scaffold " << scaffold_id << '\n';
        const auto leading = EndOfRun(sequence, 0, true);
        const bool only_gap = leading == sequence.size();
        // An all-N scaffold has no pair of anchors. Keep it as one standalone
        // contig; the legacy split could point it at another scaffold's contig.
        std::size_t begin = only_gap ? 0 : leading;
        int ordinal = 0;
        while (begin < sequence.size()) {
            const auto end = only_gap ? sequence.size() : EndOfRun(sequence, begin, false);
            const auto next = EndOfRun(sequence, end, true);
            if (contig_id == std::numeric_limits<unsigned int>::max())
                throw std::runtime_error("too many contigs");
            WriteContig(contigs, ++contig_id, sequence, begin, end);
            ContigDetail detail{};
            detail.contig_id = contig_id;
            detail.orientation = true;
            detail.gap_size = static_cast<int>(next - end);
            detail.contig_len = static_cast<int>(end - begin);
            detail.start_pos = static_cast<int>(begin + 1);
            detail.scaff_index = ++ordinal;
            detail.scaff_id = scaffold_id;
            if (!only_gap && ordinal == 1 && leading != 0)
                detail.extra[ContigDetail::PREV_N] = std::to_string(leading);
            info << detail.ToString() << '\n';
            begin = next;
        }
        if (!contigs || !info || !names)
            throw std::runtime_error("failed to write split record: " + scaffold.head.Id);
    }

    void Finish(std::ofstream &stream, const std::string &path)
    {
        stream.close();
        if (!stream)
            throw std::runtime_error("failed to close output: " + path);
    }
}

void BGIQD::NATIVE::SplitScaffolds(const std::string &input, const std::string &prefix)
{
    std::unique_ptr<std::istream> source(BGIQD::FILES::FileReaderFactory::GenerateReaderFromFileName(input));
    if (!source)
        throw std::runtime_error("cannot open input: " + input);

    BGIQD::SOAP2::FileNames paths;
    paths.Init(prefix);
    std::ofstream contigs(paths.contig());
    std::ofstream info(paths.orignial_scaff_infos());
    std::ofstream names(paths.name_map());
    if (!contigs || !info || !names)
        throw std::runtime_error("cannot open split outputs for prefix: " + prefix);

    Scaffold scaffold;
    int scaffold_id = 0;
    unsigned int contig_id = 0;
    while (Reader::LoadNextFasta(*source, scaffold)) {
        if (scaffold_id == std::numeric_limits<int>::max())
            throw std::runtime_error("too many scaffolds");
        WriteScaffold(scaffold, ++scaffold_id, contig_id, contigs, info, names);
    }
    if (source->bad() || !source->eof())
        throw std::runtime_error("failed to read input: " + input);
    Finish(contigs, paths.contig());
    Finish(info, paths.orignial_scaff_infos());
    Finish(names, paths.name_map());
}

#ifndef TGS_NO_STAGE_MAIN
int main(int argc, char **argv)
{
    START_PARSE_ARGS
        DEFINE_ARG_REQUIRED(std::string, input_scaff, "input scaffold FASTA");
        DEFINE_ARG_REQUIRED(std::string, prefix, "output prefix (.contig, .orignial_scaff_infos, .name_map)");
    END_PARSE_ARGS;

    try {
        BGIQD::NATIVE::SplitScaffolds(input_scaff.to_string(), prefix.to_string());
    } catch (const std::exception &error) {
        std::cerr << "tgsseqsplit: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
#endif
