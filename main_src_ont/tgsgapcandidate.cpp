#ifndef TGS_NO_STAGE_MAIN
#include "common/args/argsparser.h"
#endif
#include "common/log/log.h"
#include "common/log/logfilter.h"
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
#include "appcommon/SubSets.h"
#include "appcommon/NonRepeatFilter.h"

#include <map>
#include <vector>
#include <set>
#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <stdexcept>

namespace {

using BGIQD::PAF::Contig2ONTReads;

struct AppConfig
{

    std::string  contig_2_ont_paf_file ;

    BGIQD::ONT::ReadSequences reads;

    BGIQD::PAF::ContigAlignments aligned_data;

    BGIQD::stLFR::ScaffInfoHelper scaff_info_helper;

    BGIQD::LOG::logger loger;

    void Init(std::ostream *log)
    {
        BGIQD::LOG::logfilter::singleton().
            get("TGSGapCandidate",BGIQD::LOG::loglevel::INFO, loger, log);
    }

    void LoadONTReads()
    {
        BGIQD::LOG::timer timer(loger, "LoadONTReads");
        BGIQD::ONT::LoadAlignedReads(ont_read_a, ont_read_q, aligned_data, reads);
        loger << BGIQD::LOG::lstart() << "Loaded aligned long reads: "
              << reads.size() << BGIQD::LOG::lend();
    }

    void LoadScaffInfo(std::istream &layout)
    {
        BGIQD::LOG::timer t(loger,"LoadScaffInfo");
        scaff_info_helper.LoadAllScaff(layout);
    }

    int max_hang = 2000;
    float fa = 1.0f;
    float fb = 6.0f;

    std::map<std::string , BGIQD::SUBSETS::SubSets> pos_caches;
    std::map<std::string , BGIQD::NONREPEAT::NonRepeatFilter> pos_caches_non;
    std::vector<std::tuple<std::string ,int,int , bool ,int , int > > pos_caches_split;

    void UpdatePosCache(const std::string & name , int s , int e ,bool need_reverse,int curr_scaff_id, int curr_gap_id )
    {
        if( candidate_merge )
        {
            if (s > e)
                throw std::runtime_error("invalid candidate interval for read: " + name);
            pos_caches[name].Push(s,e,curr_scaff_id,curr_gap_id);
        }
        else
            pos_caches_split.push_back( std::make_tuple( name ,s  , e ,need_reverse, curr_scaff_id, curr_gap_id ) );
    }

    void UpdateNonRepeatCache(const std::string & name , int s , int e  ,int curr_scaff_id, int curr_gap_id)
    {
        pos_caches_non[name].Init(candidate_max, candidate_shake_factor,curr_scaff_id,curr_gap_id);
        pos_caches_non[name].Push(s,e);
    }

    void CleanNonRepeatCache()
    {
        for(auto & pair : pos_caches_non )
        {
            const auto & name = pair.first ;
            int s , e ;
            while( pair.second.Pop(s,e))
                UpdatePosCache(name,s,e,false,pair.second.scaff_id,pair.second.gap_id);
        }
        pos_caches_non.clear();
    }

    bool LogAllChoose( const BGIQD::ONT::ONT2GapInfos & chooses ,
            const BGIQD::stLFR::ContigDetail & prev ,int curr_scaff_id, int curr_gap_id)
    {
        bool succ = false ;
        for ( const auto & pair : chooses )
        {
            //auto & pair = chooses.front() ;
            auto  m1 = pair.from  ;
            auto  m2 = pair.to ;
            const BGIQD::stLFR::PairPN & tmp = pair.pair_info  ;
            m1 = m1.Flatten();
            m2 = m2.Flatten();

            if (tmp.gap_size > 0 )
            {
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
                    cut_start = m2.target_end;
                    need_reverse = true ;
                }
                const auto & ont_read = reads.at(m1.target_name).atcgs ;
                if( cut_start<0 ||  cut_start + cut_len  >= (int) ont_read.size() )
                {
                    continue ;
                }
                // expand 2K from left & right
                int new_cut_start =cut_start - max_hang;
                if(new_cut_start <0 ) new_cut_start = 0 ;
                cut_len += cut_start - new_cut_start ;
                if( new_cut_start + cut_len +max_hang >= (int)ont_read.size() )
                {
                    cut_len = ont_read.size() - new_cut_start -1 ;
                }
                else 
                    cut_len += max_hang ;
                cut_start = new_cut_start;
                succ = true;
                if( ! candidate_shake_filter )
                    UpdatePosCache(m1.target_name,cut_start , cut_start+cut_len-1 , false,curr_scaff_id,curr_gap_id);
                else
                    UpdateNonRepeatCache(m1.target_name,cut_start , cut_start+cut_len-1,curr_scaff_id,curr_gap_id);
            }
            else if ( tmp.gap_size < 0 && tmp.gap_size >= -max_hang )
            {
                int cut_start = 0 ;
                int cut_len = -tmp.gap_size ;
                bool need_reverse = false ;
                if( ( m1.query_char == '+' && prev.orientation)
                        ||  ( m1.query_char == '-' && !prev.orientation ) )
                {
                    cut_start = m1.target_end ;
                }
                else
                {
                    cut_start = m2.target_end;
                    need_reverse = true ;
                }
                cut_start = cut_start -cut_len +1  ;
                const auto & ont_read = reads.at(m1.target_name).atcgs ;
                //  ONT is too short.
                if( cut_start < 0 || cut_start + cut_len >=(int) ont_read.size() )
                    continue ;
                if ( cut_len < max_hang )
                {
                    int append = ( max_hang -cut_len )/2;
                    if( cut_start > append )
                    {
                        cut_start = cut_start - append ;
                        cut_len = cut_len + append ;
                    }
                    else
                    {
                        cut_len = cut_len + cut_start ;
                        cut_start = 0 ;
                    }
                    if( cut_start + cut_len + append >= (int) ont_read.size() )
                    {
                        cut_len += (int) ont_read.size() - (cut_start + cut_len) -1 ;
                    }
                    else
                    {
                        cut_len += append ;
                    }
                }
                if( cut_start<0 ||  cut_start + cut_len  >= (int) ont_read.size() )
                {
                    continue ;
                }
                succ = true;
                if( ! candidate_shake_filter )
                    UpdatePosCache(m1.target_name,cut_start , cut_start+cut_len-1, false,curr_scaff_id,curr_gap_id);
                else
                    UpdateNonRepeatCache(m1.target_name,cut_start , cut_start+cut_len-1,curr_scaff_id,curr_gap_id);
            }
        }
        CleanNonRepeatCache();
        return succ;
    }


    void SortAndFilterChoose( BGIQD::ONT::ONT2GapInfos & chooses  )
    {
        std::map<std::string , BGIQD::ONT::ONT2GapInfos>  all_choose ;

        for ( const auto & pair : chooses )
        {
            //auto & pair = chooses.front() ;
            auto  target  = pair.from.target_name  ;
            all_choose[target].push_back(pair);
        }
        for( auto & itr : all_choose )
        {
            if( itr.second.size() >1 )
            {
                //TODO sort by score
                BGIQD::ONT::SortMatchScoreMore(itr.second,max_hang,fa,fb);
            }
        }
        chooses.clear();
        for( auto & itr : all_choose )
        {
            int i = 0 ;
            for( const auto & item : itr.second )
            {
                chooses.push_back(item);
                i++ ;
                if( i >= candidate_max && ( !candidate_shake_filter ) )
                    break ;
            }
        }
    }

    int FindChoose(const Contig2ONTReads & map_info1 
            , const Contig2ONTReads & map_info2
            , const std::string & read_name 
            , const BGIQD::stLFR::PairPN & scaff_pn
            , BGIQD::ONT::ONT2GapInfos & chooses 
            ){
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
            }
        }
        return used_pair ;
    }

    void ParseAllGap()
    {
        BGIQD::LOG::timer t(loger,"ParseAllGap");

        int gap_tatal = 0 ;
        int no_common = 0 ;
        int no_choose = 0 ;
        int no_match = 0 ;
        int nread_limit = 0;
        int noverlap_f = 0 ;

        BGIQD::FREQ::Freq<int> gap_both_read_freq ;
        BGIQD::FREQ::Freq<int> gap_oo_read_freq ;
        BGIQD::FREQ::Freq<int> filler_choose_freq ;
        BGIQD::FREQ::Freq<int> a_read_oo_choose_freq ;

        int gap_id = 0 ;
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
                gap_id = prev.contig_id ;
                BGIQD::stLFR::PairPN scaff_pn;
                if (prev.contig_id == next.contig_id)
                    throw std::runtime_error("repeated adjacent contig in scaffold: " + std::to_string(prev.contig_id));
                scaff_pn.InitFromScaffInfo(prev,next);
                int used_read = 0 ;
                BGIQD::ONT::ONT2GapInfos chooses ;
                BGIQD::ONT::ONT2GapInfos others;
                for( const auto & read_name : commons )
                {
                    int used_pair = FindChoose(map_info1,map_info2
                            ,read_name,scaff_pn,chooses);
                    if( used_pair > 0 )
                        used_read ++ ;
                    a_read_oo_choose_freq.Touch(used_pair);
                }
                gap_oo_read_freq.Touch(used_read);
                filler_choose_freq.Touch(chooses.size());
                if( chooses.empty() )
                {
                    no_choose ++ ;
                    continue;
                }
                if( used_read <min_nread)
                {
                    nread_limit ++;
                    continue;
                }
                if( max_nread >0 && used_read >max_nread )
                {
                    nread_limit ++;
                    continue;
                }
                if( candidate_max > 0 )
                    SortAndFilterChoose(chooses);
                if(LogAllChoose(chooses,prev,curr_scaff_id,curr_gap_id) == false)
                    noverlap_f ++ ;
            }
        }
        loger<<BGIQD::LOG::lstart()<<"#gaps : "<<gap_tatal<<BGIQD::LOG::lend() ;
        loger<<BGIQD::LOG::lstart()<<"#failed by no alignment: "<<no_match<<BGIQD::LOG::lend() ;
        loger<<BGIQD::LOG::lstart()<<"#failed by no common alignment: "<<no_common<<BGIQD::LOG::lend() ;
        loger<<BGIQD::LOG::lstart()<<"#failed by orientation check: "<<no_choose<<BGIQD::LOG::lend() ;
        loger<<BGIQD::LOG::lstart()<<"#failed by nread check: "<<nread_limit<<BGIQD::LOG::lend() ;
        loger<<BGIQD::LOG::lstart()<<"#failed by overlap check: "<<noverlap_f<<BGIQD::LOG::lend() ;
    }

    void PrintCandidate(std::ostream &output)
    {
        BGIQD::FREQ::Freq<int>  cut_freq ;
        long long candidate_id = 0;
        long long total_used_base = 0 ;
        long long total_cut = 0;
        for( auto & pair : pos_caches )
        {
            const auto & ont_read = reads.at(pair.first).atcgs ;
            total_used_base += ont_read.size();
            long long this_cut = 0 ;
            int s , e ;
            while( pair.second.Pop(s,e) )
            {
                candidate_id ++ ;
                this_cut += e-s+1 ;
                output<<">seq_"<<candidate_id
                         <<"    #read_name:"<<pair.first
                         <<"    #read_start:"<<s
                         <<"    #read_end:"<<e
                         <<"    #scaff_id:"<<pair.second.scaff_id
                         <<"    #gap_id:"<<pair.second.gap_id
                         <<'\n';
                output<<ont_read.substr(s,e-s+1)<<'\n';
            }
            total_cut += this_cut ;
            cut_freq.Touch( (this_cut) *100/ont_read.size() );
        }
        for(const auto & data: pos_caches_split )
        {
            std::string name ; int s , e ;bool need_reverse; int scaff_id; int  gap_id;
            std::tie(name,s,e,need_reverse,scaff_id,gap_id)=data;
            const auto & ont_read = reads.at(name).atcgs ;
            candidate_id ++ ;
            output<<">seq_"<<candidate_id
                     <<"    #read_name:"<<name
                     <<"    #read_start:"<<s
                     <<"    #read_end:"<<e
                     <<"    #scaff_id:"<<scaff_id
                     <<"    #gap_id:"<<gap_id
                     <<'\n';
            if( ! need_reverse )
                output<<ont_read.substr(s,e-s+1)<<'\n';
            else 
                output<<BGIQD::SEQ::seqCompleteReverse(ont_read.substr(s,e-s+1))<<'\n';
        }
        if( candidate_merge )
        {
            loger<<BGIQD::LOG::lstart()<<" Total orignal sequence length : "
                <<total_used_base<<BGIQD::LOG::lend() ;
            loger<<BGIQD::LOG::lstart()<<" Total sub sequence length : "
                <<total_cut<<BGIQD::LOG::lend() ;
            loger<<BGIQD::LOG::lstart()<<" Sub sequence percent freq : \n"
                <<cut_freq.ToString()<<BGIQD::LOG::lend() ;
        }
    }

    std::string ont_read_a  ;
    std::string ont_read_q  ;
    int min_match = 0;
    int max_nread = -1;
    int min_nread = 1;
    float min_idy = 0.0f;
    bool candidate_merge = false;
    int candidate_max = -1;
    bool candidate_shake_filter = false;
    float candidate_shake_factor = 0.7f;

    void Run(std::istream &layout, std::ostream &output, std::ostream *log)
    {
        Init(log);
        BGIQD::LOG::timer t(loger,"TGSGapCandidata");
        if (!BGIQD::PAF::LoadContigAlignments(contig_2_ont_paf_file,
                min_match, min_idy, aligned_data, loger))
            throw std::runtime_error("failed to load PAF: " + contig_2_ont_paf_file);
        LoadScaffInfo(layout);
        LoadONTReads();
        ParseAllGap();
        PrintCandidate(output);
        output.flush();
        if (!output)
            throw std::runtime_error("failed to write candidate FASTA");
    }
};

} // namespace

void BGIQD::NATIVE::SelectCandidates(const std::string &reads, const std::string &paf,
                                     const std::string &layout, const std::string &output,
                                     int min_nread, int max_nread, int max_candidate, std::ostream *log)
{
    AppConfig config;
    config.ont_read_a = reads;
    config.contig_2_ont_paf_file = paf;
    config.min_nread = min_nread;
    config.max_nread = max_nread;
    config.candidate_max = max_candidate;
    // Match the pipeline's candidate selection flags, not the bare CLI defaults.
    config.candidate_merge = true;
    config.candidate_shake_filter = true;
    std::ifstream layout_stream(layout);
    if (!layout_stream)
        throw std::runtime_error("cannot open scaffold layout: " + layout);
    std::ofstream output_stream(output);
    if (!output_stream)
        throw std::runtime_error("cannot open candidate FASTA: " + output);
    config.Run(layout_stream, output_stream, log);
    output_stream.close();
    if (!output_stream)
        throw std::runtime_error("failed to close candidate FASTA: " + output);
}

#ifndef TGS_NO_STAGE_MAIN
int main(int argc , char ** argv)
{
    START_PARSE_ARGS
        DEFINE_ARG_REQUIRED(std::string,contig2ont_paf ,"the paf file that map contig into ont reads.");
    DEFINE_ARG_OPTIONAL(std::string,ont_reads_q,"the ont reads in fastq format.","");
    DEFINE_ARG_OPTIONAL(std::string,ont_reads_a,"the ont reads in fasta format.","");
    DEFINE_ARG_OPTIONAL(int, max_hang,"max hang for ont","2000");
    DEFINE_ARG_OPTIONAL(float, factor_a,"factor_a for ont aligned factor","1");
    DEFINE_ARG_OPTIONAL(float, factor_b,"factor_b for ont idy factor","6");
    DEFINE_ARG_OPTIONAL(int, min_match,"min match for ont","0");
    DEFINE_ARG_OPTIONAL(int, min_nread,"min read to cross the gap","1");
    DEFINE_ARG_OPTIONAL(int, max_nread,"max read to cross the gap","-1");
    DEFINE_ARG_OPTIONAL(float, min_idy,"min idy for ont","0");
    DEFINE_ARG_OPTIONAL(bool , candidate_merge , "merge cadidates from same reads with overlaps ","0");
    DEFINE_ARG_OPTIONAL(bool , candidate_shake_filter, "filter cadidates that overlaps with others","0");
    DEFINE_ARG_OPTIONAL(float , candidate_shake_factor, "factor to detect a overlaps","0.7");
    DEFINE_ARG_OPTIONAL(int , candidate_max , "max number of candidates that 1 reads can provide for 1 gap , -1 means all","-1");
    END_PARSE_ARGS;

    AppConfig config;
    if( ! ont_reads_q.setted && ! ont_reads_a.setted )
        FATAL("please give the ont reads !!!");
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
    config.max_hang = max_hang.to_int();
    config.fa = factor_a.to_float();
    config.fb = factor_b.to_float();
    config.min_match = min_match.to_int();
    config.min_nread = min_nread.to_int();
    config.max_nread = max_nread.to_int();
    config.min_idy = min_idy.to_float() ;
    config.contig_2_ont_paf_file = contig2ont_paf.to_string() ;
    config.candidate_merge = candidate_merge.to_bool();
    config.candidate_max = candidate_max.to_int();
    config.candidate_shake_factor = candidate_shake_factor.to_float();
    config.candidate_shake_filter = candidate_shake_filter.to_bool();

    try {
        config.Run(std::cin, std::cout, nullptr);
    } catch (const std::exception &error) {
        std::cerr << "tgsgapcandidate: " << error.what() << '\n';
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
#endif // TGS_NO_STAGE_MAIN

