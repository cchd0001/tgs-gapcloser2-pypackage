#include "common/test/Test.h"
#include "biocommon/fasta/fasta.h"

#include <sstream>
#include <stdexcept>
#include <utility>

TEST_MODULE_INIT(FastaTest)

using namespace BGIQD::FASTA;

typedef Fasta<SOAP2ContigHead> FastaTest;
typedef Fasta<NormalHead> FastaTest1;

typedef FastaReader<FastaTest> Reader;
typedef FastaReader<FastaTest1> Reader1;

    std::string  input = ">3 length 64 cvg_0.0_tip_0\n\
AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAATTAGCCAAGCGTG\n\
AGTCAA\n\
>5 length 64 cvg_0.0_tip_1\n\
AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAATTTGTCAGGCCCAGT\n\
AGTCATT\n\
>7 length 64 cvg_0.0_tip_0\n\
AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAGTAGATGGGGCCTCAG\n\
AGTCATTC\n\
>9 length 64 cvg_0.0_tip_0\n\
AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAGGAGGGAGGTGGGGGAGAA\n\
AGTCATTCA\n\
>11 length 64 cvg_0.0_tip_0\n\
AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAATCAGCTGGGCATGGTGGCGC\n\
AGTCATTCAA\n\
";

TEST(LoadTest01)
{
    std::istringstream ist(input);
    FastaTest test ;
    int i = 0 ;
    while( Reader::LoadNextFasta(ist,test) )
    {
        i++;
        CHECK(unsigned(i*2+1),test.head.contigId);
        CHECK(69+i , test.seq.Len() );
    }
    CHECK( 5 , i );
}
TEST(LoadTest02)
{
    std::istringstream ist(input);
    FastaTest1 test ;
    int i = 0 ;
    while( Reader1::LoadNextFasta(ist,test) )
    {
        i++;
        CHECK(69+i , test.seq.Len() );
    }
    CHECK( 5 , i );
}

TEST(LoadTest03)
{
    std::istringstream ist(input);
    std::vector<FastaTest> buffer;
    Reader::LoadAllFasta(ist,buffer);
    CHECK( 5 , buffer.size() );
    for( int i = 0 ; i < 5 ; i++ )
    {
        CHECK( 70 + i , buffer[i].seq.Len() );
    }
}

TEST(LoadTest04)
{
    std::istringstream ist(input);
    std::vector<FastaTest1> buffer;
    Reader1::LoadAllFasta(ist,buffer);
    CHECK( 5 , buffer.size() );
    for( int i = 0 ; i < 5 ; i++ )
    {
        CHECK( 70 + i , buffer[i].seq.Len() );
    }
}

namespace {
    using NamedFasta = Fasta<Id_Desc_Head>;
    using NamedReader = FastaReader<NamedFasta>;

    // The default streambuf cannot seek. It exposes the supplied bytes verbatim.
    class NonSeekableBuffer : public std::streambuf
    {
    public:
        explicit NonSeekableBuffer(std::string text) : text_(std::move(text))
        {
            setg(&text_[0], &text_[0], &text_[0] + text_.size());
        }

    private:
        std::string text_;
    };

    void Require(bool condition, const char * message)
    {
        if (!condition)
            throw std::runtime_error(message);
    }

    void ExpectRecord(const NamedFasta & record, const char * header, const char * sequence)
    {
        Require(record.head.Head() == header && record.seq.atcgs == sequence, header);
    }
}

TEST(InterleavedFastaStreams)
{
    NonSeekableBuffer left_data(">left1\r\nA\r\n\r\nC\r\n>left2 note\r\nG");
    NonSeekableBuffer right_data(">right1\nT\n>right2\nCC\n");
    std::istream left(&left_data);
    std::istream right(&right_data);
    NamedFasta record;
    Require(NamedReader::LoadNextFasta(left, record), "missing first left record");
    ExpectRecord(record, ">left1", "AC");
    Require(NamedReader::LoadNextFasta(right, record), "missing first right record");
    ExpectRecord(record, ">right1", "T");

    std::vector<NamedFasta> remainder{record};
    NamedReader::LoadAllFasta(left, remainder);
    Require(remainder.size() == 2, "LoadAllFasta must append the last left record");
    ExpectRecord(remainder[0], ">right1", "T");
    ExpectRecord(remainder[1], ">left2 note", "G");

    Require(NamedReader::LoadNextFasta(right, record), "missing final right record");
    ExpectRecord(record, ">right2", "CC");
    Require(!NamedReader::LoadNextFasta(right, record) && !record.Is_Setted(), "right stream not exhausted");
}

TEST(SkipEmptyFastaRecords)
{
    std::istringstream ist("\r\nstray\n>\r\nT\r\n>a note\r\nAC\r\n> \t\r\nTG\n"
                           ">no_sequence\n\t \r\n>b\nG\n>no_final_sequence");
    std::vector<NamedFasta> records;
    NamedReader::LoadAllFasta(ist, records);
    Require(records.size() == 2, "expected two valid records");
    ExpectRecord(records[0], ">a note", "AC");
    ExpectRecord(records[1], ">b", "G");
}

TEST(EmptyOrFailedFastaInput)
{
    for (const auto text : {"", "\r\n\t \r\n", ">\r\nT", ">header"})
    {
        std::istringstream ist(text);
        NamedFasta record;
        Require(!NamedReader::LoadNextFasta(ist, record) && !record.Is_Setted(), "expected no record");
        std::istringstream all(text);
        std::vector<NamedFasta> records;
        NamedReader::LoadAllFasta(all, records);
        Require(records.empty(), "expected an empty record list");
    }

    std::istringstream failed(">header\nT\n");
    failed.setstate(std::ios::failbit);
    NamedFasta record;
    Require(!NamedReader::LoadNextFasta(failed, record) && !record.Is_Setted(), "expected no record on failure");
}
