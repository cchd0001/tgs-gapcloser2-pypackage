#ifndef TGS_NO_STAGE_MAIN
#include "common/args/argsparser.h"
#endif
#include "common/log/log.h"
#include "common/log/logfilter.h"
#include <fstream>
#include "common/files/file_reader.h"
#include "common/string/stringtools.h"
#include "common/error/Error.h"
#include "common/stl/mapHelper.h"
#include "common/freq/freq.h"

#include "appcommon/LoadReads.h"
#include "appcommon/NativeStages.h"
#include "biocommon/seq/tool_func.h"

#include "appcommon/contigPairInfo.h"
#include "appcommon/ScaffInfo.h"
#include "appcommon/ONT2Gap.h"
#include "appcommon/AlignMinimap2.h"
#include "appcommon/fileName.h"

#include <map>
#include <vector>
#include <set>
#include <algorithm>
#include <cstdlib>
#include <stdexcept>

namespace {

using ContigRead = BGIQD::FASTA::Fasta<BGIQD::FASTA::SOAP2ContigHead>;
using ContigReader = BGIQD::FASTA::FastaReader<ContigRead>;

typedef BGIQD::SEQ::seq Seq;

struct AppConfig
{

    std::string  contig_2_ont_paf_file ;

    BGIQD::ONT::ReadSequences reads;

    std::map<unsigned int , Seq> contigs;

    BGIQD::PAF::ContigAlignments aligned_data;

    BGIQD::stLFR::ScaffInfoHelper scaff_info_helper;

    BGIQD::LOG::logger loger;

    BGIQD::SOAP2::FileNames fNames;
    std::ostream *diagnostics = &std::cerr;

    void Init(const std::string &prefix, std::ostream *log)
    {
        fNames.Init(prefix);
        diagnostics = log ? log : &std::cerr;
        BGIQD::LOG::logfilter::singleton().
            get("TGSGapCloser",BGIQD::LOG::loglevel::INFO, loger, log);
    }


    void LoadONTReads()
    {
        BGIQD::LOG::timer timer(loger, "LoadONTReads");
        BGIQD::ONT::LoadAlignedReads(ont_read_a, ont_read_q, aligned_data, reads);
    }
    void LoadContig()
    {
        const auto path = fNames.contig();
        std::unique_ptr<std::istream> input(BGIQD::FILES::FileReaderFactory::GenerateReaderFromFileName(path));
        if (!input)
            throw std::runtime_error("cannot open contigs: " + path);
        ContigRead record;
        while (ContigReader::LoadNextFasta(*input, record))
            contigs[record.head.contigId] = std::move(record.seq);
        if (input->bad() || !input->eof())
            throw std::runtime_error("failed to read contigs: " + path);
    }

    void LoadScaffInfo()
    {
        BGIQD::LOG::timer t(loger,"LoadScaffInfo");
        const auto path = fNames.orignial_scaff_infos();
        std::ifstream input(path);
        if (!input)
            throw std::runtime_error("cannot open scaffold layout: " + path);
        scaff_info_helper.LoadAllScaff(input);
    }

    float min_idy_oc = 0.75f;
    float min_af_oc = 0.2f;
    int min_contigtail_cut = 500;
    int VerifyOverlap(
            unsigned int left  ,
            bool l_orientation ,
            unsigned int right ,
            bool r_orientation ,
            int overlap_len )
    {
        const auto &left_contig_fa = contigs.at(left);
        const auto &right_contig_fa = contigs.at(right);
        int cut_len = float(overlap_len) *1.5 ;
        //at least 500 bp .
        if ( cut_len < min_contigtail_cut ) cut_len = min_contigtail_cut;
        std::string left_str ;
        std::string right_str ;

        int left_len = left_contig_fa.Len() < cut_len ? 
            left_contig_fa.Len() : cut_len ;
        int left_cut_start = 0 ;
        if( l_orientation )
            left_cut_start = left_contig_fa.Len() - left_len ;
        left_str = left_contig_fa.atcgs.substr(left_cut_start,left_len);
        if( ! l_orientation )
            left_str = BGIQD::SEQ::seqCompleteReverse(left_str);

        int right_len = right_contig_fa.Len() < cut_len ? 
            right_contig_fa.Len() : cut_len ;
        int right_cut_start = 0 ;
        if( ! r_orientation )
            right_cut_start = right_contig_fa.Len() - right_len ;
        right_str = right_contig_fa.atcgs.substr(right_cut_start,right_len);
        if( ! r_orientation )
            right_str = BGIQD::SEQ::seqCompleteReverse(right_str);

        int ret = BGIQD::ALIGN_MINIMAP2::CheckOverlap(left_str,
                right_str, min_af_oc, min_idy_oc, overlap_len, *diagnostics);
        if( ret < 0 )
            return -1 ;
        else
            return left_len - ret ;
    }

    int max_ignored_overlap = 50;
    void ParseAllGap()
    {
        BGIQD::LOG::timer t(loger,"ParseAllGap");

        int gap_tatal = 0 ;
        int no_common = 0 ;
        int no_choose = 0 ;
        int no_match = 0 ;
        int cut_err = 0 ;
        int scaff_negotive_gap_size = 0 ;
        int ont_negotive_gap_size = 0 ;
        int overlap_failed = 0 ;
        int gap_size_failed = 0 ;
        BGIQD::FREQ::Freq<int> gap_both_read_freq ;
        BGIQD::FREQ::Freq<int> gap_oo_read_freq ;
        BGIQD::FREQ::Freq<int> filler_choose_freq ;
        BGIQD::FREQ::Freq<int> a_read_oo_choose_freq ;
        BGIQD::FREQ::Freq<int> idy_freq;;

        for( auto & pair : scaff_info_helper.all_scaff )
        {
            auto & a_scaff = pair.second.a_scaff ;
            int curr_scaff_id = pair.second.scaff_id ;
            for( int i = 1 ; i < (int) a_scaff.size() ; i++ )
            {
                int curr_gap_id = i;
                gap_tatal ++ ;
                auto & prev = a_scaff.at(i-1);
                auto & next = a_scaff.at(i) ;
                auto itr1 = aligned_data.find(prev.contig_id) ;
                auto itr2 = aligned_data.find(next.contig_id) ;
                if( itr1 == aligned_data.end() || itr2 == aligned_data.end() )
                {
                    no_match ++ ;
                    continue ;
                }
                auto & map_info1 = itr1->second ;
                auto & map_info2 = itr2->second ;
                std::set<std::string> commons;

                for( const auto & pair : map_info1 )
                {
                    if( map_info2.find( pair.first) != map_info2.end() )
                        commons.insert(pair.first);
                }

                gap_both_read_freq.Touch(commons.size());
                if( commons.empty() )
                {
                    no_common ++ ;
                    continue;
                }
                BGIQD::stLFR::PairPN scaff_pn;
                if (prev.contig_id == next.contig_id)
                    throw std::runtime_error("repeated adjacent contig in scaffold: " + std::to_string(prev.contig_id));
                scaff_pn.InitFromScaffInfo(prev,next);
                int used_read = 0 ;
                BGIQD::ONT::ONT2GapInfos chooses ;
                BGIQD::ONT::ONT2GapInfos others;
                //std::vector< std::pair< BGIQD::PAF::PAF_Item , BGIQD::PAF::PAF_Item> > chooses;
                //std::vector< std::pair< BGIQD::PAF::PAF_Item , BGIQD::PAF::PAF_Item> > others;
                for( const auto & read_name : commons )
                {
                    auto & prev_matched_infos = map_info1.at(read_name) ;
                    auto & next_matched_infos = map_info2.at(read_name) ;
                    int used_pair = 0 ;
                    for( const auto & m1  : prev_matched_infos )
                    {
                        for( const auto & m2 : next_matched_infos )
                        {
                            BGIQD::stLFR::PairPN ont_pn ;
                            ont_pn.InitFromPAF(m1,m2);
                            if( ont_pn.type == scaff_pn.type )
                            {
                                used_pair ++ ;
                                chooses.push_back({ m1 , m2 , ont_pn });
                                //chooses.push_back(std::make_pair( m1 , m2 ));
                            }
                            else
                            {
                            }
                        }
                    }
                    if( used_pair > 0 )
                        used_read ++ ;
                    a_read_oo_choose_freq.Touch(used_pair);
                }
                BGIQD::ONT::SortMatchScoreMore(chooses,max_hang,fa,fb);

                gap_oo_read_freq.Touch(used_read);
                filler_choose_freq.Touch(chooses.size());
                if( chooses.empty() )
                {
                    no_choose ++ ;
                    continue ;
                }
                bool ont_overlap = false ;
                bool checked  = false ;
                // Random choose the 1th 1 choose .
                int pass_gap_size = 0 ;
                for ( const auto & pair : chooses )
                {
                    //auto & pair = chooses.front() ;
                    auto  m1 = pair.from  ;
                    auto  m2 = pair.to ;
                    m1 = m1.Flatten();
                    m2 = m2.Flatten();
                    const BGIQD::stLFR::PairPN & tmp = pair.pair_info  ;
                    //tmp.InitFromPAF(m1,m2);

                    // trust contig overlap first 
                    if( scaff_pn.gap_size < 0 )
                    {
                        scaff_negotive_gap_size ++ ;
                        idy_freq.Touch(int(m1.IDY()*100));
                        idy_freq.Touch(int(m2.IDY()*100));
                        checked = true ;
                        break;
                    }
                    bool pass_gap_size_check = true ;
                    if( use_gapsize_check ) {
                        pass_gap_size_check = false ;
                        if ( std::abs(tmp.gap_size)<= min_gapsize_ignore
                                && std::abs(scaff_pn.gap_size) <= min_gapsize_ignore ) {
                            pass_gap_size_check = true ;
                        }
                        else {
                            // A zero estimate has no relative difference; only the
                            // absolute tolerance above can accept a candidate for it.
                            if (scaff_pn.gap_size != 0) {
                                const auto diff = (static_cast<long long>(tmp.gap_size) - scaff_pn.gap_size)
                                    * 100 / std::abs(scaff_pn.gap_size);
                                pass_gap_size_check = diff >= min_gap_diff && diff <= max_gap_diff;
                            }
                            if (!pass_gap_size_check)
                                (*diagnostics)<<"an ignored candidate: orignal gapsize = "<<scaff_pn.gap_size<<" but segement says gapsize="<<tmp.gap_size<<std::endl;
                        }
                    }
                    if( ! pass_gap_size_check )
                        continue ;
                    pass_gap_size ++ ;
                    if( tmp.gap_size < 0 )
                    {
                        ont_overlap = true ;
                        (*diagnostics)
                               <<"overlap check c1="<< prev.contig_id<<'\t'
                               <<"and Try c2="<< next.contig_id<<'\t'
                                <<tmp.gap_size<<'\n';
                        if( tmp.gap_size < -max_hang *1.3 )
                            continue ;

                        // verify this overlap
                        //const auto & left = contigs
                        int true_overlap = VerifyOverlap(
                                prev.contig_id 
                              , prev.orientation
                              , next.contig_id
                              , next.orientation
                              , -tmp.gap_size 
                              );
                        if ( true_overlap > 0 ) 
                        {
                            ont_negotive_gap_size ++ ;
                            prev.gap_size = - true_overlap ;
                            checked = true ;
                            idy_freq.Touch(int(m1.IDY()*100));
                            idy_freq.Touch(int(m2.IDY()*100));
                            loger<<BGIQD::LOG::lstart()<<"###FILL LOG --- "
                                                   <<"    #scaff_id:"<<curr_scaff_id
                                                   <<"    #gap_id:"<<curr_gap_id
                                                   <<"    #read_name:"<<m1.target_name
                                                   <<"    #overlap:"<<prev.gap_size
                                                   <<"    #map1_qname:"<<m1.query_name
                                                   <<"    #map1_qstart:"<<m1.query_start
                                                   <<"    #map1_qend:"<<m1.query_end
                                                   <<"    #map1_tname:"<<m1.target_name
                                                   <<"    #map1_tstart:"<<m1.target_start
                                                   <<"    #map1_tend:"<<m1.target_end
                                                   <<"    #map2_qname:"<<m2.query_name
                                                   <<"    #map2_qstart:"<<m2.query_start
                                                   <<"    #map2_qend:"<<m2.query_end
                                                   <<"    #map2_tname:"<<m2.target_name
                                                   <<"    #map2_tstart:"<<m2.target_start
                                                   <<"    #map2_tend:"<<m2.target_end
                                                   <<BGIQD::LOG::lend();
                            break;
                        }
                        else if ( tmp.gap_size >= -max_ignored_overlap )
                        {
                            ont_negotive_gap_size ++ ;
                            prev.gap_size = tmp.gap_size ;
                            idy_freq.Touch(int(m1.IDY()*100));
                            idy_freq.Touch(int(m2.IDY()*100));
                            checked = true ;
                            loger<<BGIQD::LOG::lstart()<<"###FILL LOG --- "
                                                   <<"    #scaff_id:"<<curr_scaff_id
                                                   <<"    #gap_id:"<<curr_gap_id
                                                   <<"    #read_name:"<<m1.target_name
                                                   <<"    #overlap:"<<prev.gap_size
                                                   <<"    #map1_qname:"<<m1.query_name
                                                   <<"    #map1_qstart:"<<m1.query_start
                                                   <<"    #map1_qend:"<<m1.query_end
                                                   <<"    #map1_tname:"<<m1.target_name
                                                   <<"    #map1_tstart:"<<m1.target_start
                                                   <<"    #map1_tend:"<<m1.target_end
                                                   <<"    #map2_qname:"<<m2.query_name
                                                   <<"    #map2_qstart:"<<m2.query_start
                                                   <<"    #map2_qend:"<<m2.query_end
                                                   <<"    #map2_tname:"<<m2.target_name
                                                   <<"    #map2_tstart:"<<m2.target_start
                                                   <<"    #map2_tend:"<<m2.target_end
                                                   <<BGIQD::LOG::lend();
                            break;
                        }
                        else
                            continue ;
                    }
                    ont_overlap = false;
                    if( tmp.gap_size == 0 )
                    {
                        ont_negotive_gap_size ++ ;
                        prev.gap_size = 0 ;
                        checked = true ;
                        idy_freq.Touch(int(m1.IDY()*100));
                        idy_freq.Touch(int(m2.IDY()*100));
                        loger<<BGIQD::LOG::lstart()<<"###FILL LOG --- "
                                                   <<"    #scaff_id:"<<curr_scaff_id
                                                   <<"    #gap_id:"<<curr_gap_id
                                                   <<"    #read_name:"<<m1.target_name
                                                   <<"    #overlap:"<<prev.gap_size
                                                   <<"    #map1_qname:"<<m1.query_name
                                                   <<"    #map1_qstart:"<<m1.query_start
                                                   <<"    #map1_qend:"<<m1.query_end
                                                   <<"    #map1_tname:"<<m1.target_name
                                                   <<"    #map1_tstart:"<<m1.target_start
                                                   <<"    #map1_tend:"<<m1.target_end
                                                   <<"    #map2_qname:"<<m2.query_name
                                                   <<"    #map2_qstart:"<<m2.query_start
                                                   <<"    #map2_qend:"<<m2.query_end
                                                   <<"    #map2_tname:"<<m2.target_name
                                                   <<"    #map2_tstart:"<<m2.target_start
                                                   <<"    #map2_tend:"<<m2.target_end
                                                   <<BGIQD::LOG::lend();
                        break ;
                    }
                    idy_freq.Touch(int(m1.IDY()*100));
                    idy_freq.Touch(int(m2.IDY()*100));
                    int cut_start = 0 ;
                    int cut_len = tmp.gap_size ;
                    bool need_reverse = false ;
                    if( ( m1.query_char == '+' && prev.orientation)
                    ||  ( m1.query_char == '-' && !prev.orientation ) )
                    {
                        cut_start = m1.target_end ;
                    }
                    else
                    {
                        cut_start = m2.target_end ;
                        need_reverse = true ;
                    }
                    try{
                        const auto & ont_read = reads.at(m1.target_name).atcgs ;
                        if( cut_start<0 ||  cut_start + cut_len  >= (int) ont_read.size() )
                        {
                            cut_err ++ ;
                            continue ;
                        }
                        std::string cut_seq =  ont_read.substr(cut_start,cut_len) ;
                        if( need_reverse )
                            cut_seq = BGIQD::SEQ::seqCompleteReverse(cut_seq) ;
                        
                        loger<<BGIQD::LOG::lstart()<<"###FILL LOG --- "
                                                   <<"    #scaff_id:"<<curr_scaff_id
                                                   <<"    #gap_id:"<<curr_gap_id
                                                   <<"    #read_name:"<<m1.target_name
                                                   <<"    #fill_start:"<<cut_start
                                                   <<"    #fill_len:"<<cut_len
                                                   <<"    #reverse:"<<need_reverse
                                                   <<"    #map1_qname:"<<m1.query_name
                                                   <<"    #map1_qstart:"<<m1.query_start
                                                   <<"    #map1_qend:"<<m1.query_end
                                                   <<"    #map1_tname:"<<m1.target_name
                                                   <<"    #map1_tstart:"<<m1.target_start
                                                   <<"    #map1_tend:"<<m1.target_end
                                                   <<"    #map2_qname:"<<m2.query_name
                                                   <<"    #map2_qstart:"<<m2.query_start
                                                   <<"    #map2_qend:"<<m2.query_end
                                                   <<"    #map2_tname:"<<m2.target_name
                                                   <<"    #map2_tstart:"<<m2.target_start
                                                   <<"    #map2_tend:"<<m2.target_end
                                                   <<BGIQD::LOG::lend();
                        prev.extra[BGIQD::stLFR::ContigDetail::ONT_FILL] = cut_seq ;
                        prev.gap_size = cut_seq.size() ;
                        checked = true ;
                        break ;
                    }
                    catch( ... )
                    {
                        continue ;
                    }
                }
                if( pass_gap_size == 0 )
                {
                    gap_size_failed ++ ;
                    (*diagnostics)<<" failed pass gap size tag !"<<'\n';
                }
                if( ont_overlap &&  !checked )
                {
                    overlap_failed ++ ;
                    (*diagnostics)<<" contig overlap check failed tag !"<<'\n';
                }
            }
        }

        loger<<BGIQD::LOG::lstart()<<">the overlap cheked caused failed is "
            <<overlap_failed<<BGIQD::LOG::lend();

        loger<<BGIQD::LOG::lstart()<<">the gapsize cheked caused failed is "
            <<gap_size_failed<<BGIQD::LOG::lend();
        loger<<BGIQD::LOG::lstart()<<">the gap_total is "
            <<gap_tatal<<BGIQD::LOG::lend();

        loger<<BGIQD::LOG::lstart()<<">the no_match is "
            <<no_match<<BGIQD::LOG::lend();

        loger<<BGIQD::LOG::lstart()<<">the no choose is "
            <<no_choose<<BGIQD::LOG::lend();

        loger<<BGIQD::LOG::lstart()<<">the no common is "
            <<no_common<<BGIQD::LOG::lend();

        loger<<BGIQD::LOG::lstart()<<">the scaff_negotive_gap_size is "
            <<scaff_negotive_gap_size<<BGIQD::LOG::lend();

        loger<<BGIQD::LOG::lstart()<<">the ont_negotive_gap_size is "
            <<ont_negotive_gap_size<<BGIQD::LOG::lend();


        loger<<BGIQD::LOG::lstart()<<">the common reads count freq for a gap \n"
            <<gap_both_read_freq.ToString()<<BGIQD::LOG::lend();

        loger<<BGIQD::LOG::lstart()<<">the used idy freq is \n"
            <<idy_freq.ToString()<<BGIQD::LOG::lend();

        loger<<BGIQD::LOG::lstart()<<">the correct oo reads count freq for a gap \n"
            <<gap_oo_read_freq.ToString()<<BGIQD::LOG::lend();

        loger<<BGIQD::LOG::lstart()<<">the filler choose count freq for a gap \n"
            <<filler_choose_freq.ToString()<<BGIQD::LOG::lend();

        loger<<BGIQD::LOG::lstart()<<">the one read provide filler choose count freq for a gap \n"
            <<a_read_oo_choose_freq.ToString()<<BGIQD::LOG::lend();

        loger<<BGIQD::LOG::lstart()<<">the cut error is "
            <<cut_err<<BGIQD::LOG::lend();
    }

    void PrintScaffInfo(const std::string &path)
    {
        BGIQD::LOG::timer t(loger,"PrintScaffInfo");
        std::ofstream out(path);
        if (!out)
            throw std::runtime_error("cannot open updated scaffold layout: " + path);
        scaff_info_helper.PrintAllScaff(out);
        out.close();
        if (!out)
            throw std::runtime_error("failed to write updated scaffold layout: " + path);
    }

    std::string ont_read_a  ;
    std::string ont_read_q  ;
    int max_hang = 2000;
    int min_match = 300;
    float min_idy = 0.4f;
    float fa = 1.0f;
    float fb = 6.0f;
    bool use_gapsize_check = false;
    int min_gapsize_ignore = 100;
    int min_gap_diff = -50;
    int max_gap_diff = 100;

    void Run(const std::string &prefix, std::ostream *log, const std::string &updated_layout = {})
    {
        Init(prefix, log);
        BGIQD::LOG::timer t(loger,"TGSGapCloser");
        if (!BGIQD::PAF::LoadContigAlignments(contig_2_ont_paf_file,
                min_match, min_idy, aligned_data, loger))
            throw std::runtime_error("failed to load PAF: " + contig_2_ont_paf_file);
        LoadScaffInfo();
        LoadContig();
        LoadONTReads();
        ParseAllGap();
        PrintScaffInfo(updated_layout.empty() ? fNames.updated_scaff_infos() : updated_layout);
    }
};

} // namespace

void BGIQD::NATIVE::FillGaps(const std::string &reads, const std::string &paf,
                            const std::string &prefix, int min_match, float min_idy,
                            bool gap_size_check, std::ostream *log)
{
    FillGapsTo(reads, paf, prefix, {}, min_match, min_idy, gap_size_check, log);
}

void BGIQD::NATIVE::FillGapsTo(const std::string &reads, const std::string &paf,
                             const std::string &assembly_prefix, const std::string &updated_layout,
                             int min_match, float min_idy, bool gap_size_check, std::ostream *log)
{
    AppConfig config;
    config.ont_read_a = reads;
    config.contig_2_ont_paf_file = paf;
    config.min_match = min_match;
    config.min_idy = min_idy;
    config.use_gapsize_check = gap_size_check;
    config.Run(assembly_prefix, log, updated_layout);
}

#ifndef TGS_NO_STAGE_MAIN
int main(int argc , char ** argv)
{
    START_PARSE_ARGS
        DEFINE_ARG_REQUIRED(std::string, prefix,"the file prefix \n\
                                                Input\n\
                                                    xxx.contig\n\
                                                    xxx.orignal_scaff_infos\n\
                                                Output\n\
                                                    xxx.updated_scaff_infos");

        DEFINE_ARG_REQUIRED(std::string, contig2ont_paf ,"the paf file that map contig into ont reads.");
        DEFINE_ARG_OPTIONAL(std::string, ont_reads_q,"the ont reads in fastq format.","");
        DEFINE_ARG_OPTIONAL(std::string, ont_reads_a,"the ont reads in fasta format.","");

        DEFINE_ARG_OPTIONAL(int, max_hang,"max hang for ont","2000");
        DEFINE_ARG_OPTIONAL(int, min_match,"min match for ont","300");
        DEFINE_ARG_OPTIONAL(float, min_idy,"min idy for ont","0.4");
        DEFINE_ARG_OPTIONAL(float, factor_a,"factor_a for ont aligned factor","1");
        DEFINE_ARG_OPTIONAL(float, factor_b,"factor_b for ont idy factor","6");
        DEFINE_ARG_OPTIONAL(int , max_ignored_overlap , "max overlap size that can be ignored by overlap check","50");
        DEFINE_ARG_OPTIONAL(int , min_contigtail_cut , "min sequence length for contig aligned check","500");
        DEFINE_ARG_OPTIONAL(float ,min_idy_oc , "min idy for overlap check","0.75");
        DEFINE_ARG_OPTIONAL(float ,min_af_oc , "min aligned factor for overlap check","0.2");
        DEFINE_ARG_OPTIONAL(bool  ,use_gapsize_check, "use original gap size to filter candidate fragments","0");
        DEFINE_ARG_OPTIONAL(int   ,min_gapsize_ignore, "min gap size that can ignore gap size check","100");
        DEFINE_ARG_OPTIONAL(int   ,min_gap_diff , "reject fragment if (new_gapsize-old_gapsize)*100/old_gapsize < min_gap_diff ","-50");
        DEFINE_ARG_OPTIONAL(int   ,max_gap_diff , "reject fragment if (new_gapsize-old_gapsize)*100/old_gapsize > max_gap_diff ","100");
    END_PARSE_ARGS;

    AppConfig config;
    config.min_idy_oc = min_idy_oc.to_float();
    config.min_af_oc = min_af_oc.to_float();
    config.max_ignored_overlap = max_ignored_overlap.to_int();
    config.min_contigtail_cut = min_contigtail_cut.to_int();
    if( ! ont_reads_q.setted && ! ont_reads_a.setted )
        FATAL("please give the ont reads !!!");
    config.max_hang = max_hang.to_int();
    config.min_match = min_match.to_int();
    config.min_idy = min_idy.to_float() ;
    config.fa = factor_a.to_float();
    config.fb = factor_b.to_float();
    config.use_gapsize_check = use_gapsize_check.to_bool();
    config.min_gapsize_ignore = min_gapsize_ignore.to_int();
    config.min_gap_diff = min_gap_diff.to_int();
    config.max_gap_diff = max_gap_diff.to_int();

    if( ont_reads_a.setted )
    {
        config.ont_read_a  = ont_reads_a.to_string();
        config.ont_read_q  = "" ;
    }
    else
    {
        config.ont_read_q  = ont_reads_q.to_string();
        config.ont_read_a  = "" ;
    }

    config.contig_2_ont_paf_file = contig2ont_paf.to_string() ;

    try {
        config.Run(prefix.to_string(), nullptr);
    } catch (const std::exception &error) {
        std::cerr << "tgsgapcloser: " << error.what() << '\n';
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
#endif // TGS_NO_STAGE_MAIN

