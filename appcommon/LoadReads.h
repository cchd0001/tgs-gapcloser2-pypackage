#ifndef TGS_GAP_CLOSER_LOAD_READS_H
#define TGS_GAP_CLOSER_LOAD_READS_H

#include "appcommon/LoadPAF.h"
#include "biocommon/fasta/fasta.h"
#include "biocommon/fastq/fastq.h"
#include "common/files/file_reader.h"

#include <functional>
#include <map>
#include <memory>
#include <stdexcept>
#include <unordered_set>
#include <utility>

namespace BGIQD { namespace ONT {
    using ReadSequences = std::map<std::string, SEQ::seq>;

    namespace detail {
        struct NameHash {
            std::size_t operator()(const std::string *name) const
            { return std::hash<std::string>{}(*name); }
        };
        struct NameEqual {
            bool operator()(const std::string *left, const std::string *right) const
            { return *left == *right; }
        };
        using ReadNames = std::unordered_set<const std::string *, NameHash, NameEqual>;

        template<class Record, class Next>
        void LoadRequiredReads(std::istream &input, const std::string &path,
                               const ReadNames &required, ReadSequences &sequences, Next next)
        {
            Record record;
            while (next(input, record)) {
                if (required.count(&record.head.Id))
                    sequences[record.head.Id] = std::move(record.seq);
            }
            if (input.bad() || !input.eof())
                throw std::runtime_error("failed to read long reads: " + path);
        }
    }

    inline void LoadAlignedReads(const std::string &fasta, const std::string &fastq,
                                 const PAF::ContigAlignments &alignments, ReadSequences &sequences)
    {
        // References point into ordered PAF map keys, which stay alive for
        // the duration of the load. No extra copy of each input read name.
        detail::ReadNames required;
        for (const auto &contig : alignments)
            for (const auto &read : contig.second)
                required.insert(&read.first);
        const auto &path = fasta.empty() ? fastq : fasta;
        std::unique_ptr<std::istream> input(FILES::FileReaderFactory::GenerateReaderFromFileName(path));
        if (!input)
            throw std::runtime_error("cannot open long reads: " + path);
        if (fasta.empty()) {
            using Record = FASTQ::Fastq<FASTQ::Id_Desc_Head>;
            detail::LoadRequiredReads<Record>(*input, path, required, sequences,
                                              FASTQ::FastqReader<Record>::LoadNextFastq);
        } else {
            using Record = FASTA::Fasta<FASTA::Id_Desc_Head>;
            detail::LoadRequiredReads<Record>(*input, path, required, sequences,
                                              FASTA::FastaReader<Record>::LoadNextFasta);
        }
        // Keep the legacy last-record-wins rule for duplicate read names. Missing
        // reads can still be harmless (e.g. nonbridging hits); only lookup sites
        // require their sequence, as in the original algorithm.
    }
}}
#endif
