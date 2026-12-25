#include "appcommon/ScaffInfo.h"
#include "common/error/Error.h"

#include <cassert>
#include <cctype>
#include <sstream>
namespace BGIQD {
    namespace stLFR {

        const std::string ContigDetail::ONT_FILL = "ONT_FILL" ;
        const std::string ContigDetail::GAP_TYPE = "GAP_TYPE" ;
        const std::string ContigDetail::PREV_N   = "PREV_N" ;

        template <typename T>
        static bool ReadField(std::istream &ist, T &value)
        {
            return (ist >> value) && (ist.eof() || std::isspace(ist.peek()));
        }

        void ContigDetail::InitFromString(const std::string &line)
        {
            std::istringstream ist(line);
            std::string pos;
            ist >> std::ws;
            if (ist.peek() == '-' || !ReadField(ist, contig_id)
                || !(ist >> pos) || (pos != "+" && pos != "-")
                || !ReadField(ist, gap_size) || !ReadField(ist, contig_len)
                || !ReadField(ist, start_pos) || !ReadField(ist, scaff_index)
                || !ReadField(ist, scaff_id))
                FATAL("invalid contig record in scaffold info");

            orientation = (pos == "+");
            std::string extra_item;
            while (ist >> extra_item)
            {
                const auto sep = extra_item.find('=');
                if (sep == std::string::npos || sep == 0 || sep + 1 == extra_item.size()
                    || extra_item.find('=', sep + 1) != std::string::npos)
                    FATAL("invalid extra field for contig " << contig_id << " in scaffold info");
                extra[extra_item.substr(0, sep)] = extra_item.substr(sep + 1);
            }
        }

        std::string ContigDetail::ToString() const 
        {
            std::ostringstream ost;

            ost <<contig_id<<'\t'
                <<(orientation ? '+' : '-')<<'\t'
                <<gap_size<<'\t'
                <<contig_len<<'\t'
                <<start_pos<<'\t'
                <<scaff_index<<'\t'
                <<scaff_id;
            for( const auto & pair : extra )
            {
                ost<<'\t'<<pair.first<<'='<<pair.second ;
            }
            return ost.str();
        }

        void ScaffInfo::FormatStartPos()
        {
            int start_pos= 1 ;
            for( auto & contigd : a_scaff )
            {
                if( contigd.extra.find( ContigDetail::PREV_N) != contigd.extra.end() ) {
                    int prev_n = std::stoi( contigd.extra[ ContigDetail::PREV_N] ) ;
                    start_pos += prev_n ;
                }
                contigd.start_pos = start_pos;
                start_pos += contigd.contig_len ;
                start_pos += contigd.gap_size ;
                if( contigd.scaff_id != scaff_id )
                    contigd.scaff_id = scaff_id ;
            }
        }
        void ScaffInfo::FormatIndex()
        {
            int index = 1 ;
            for( auto & contigd : a_scaff )
            {
                contigd.scaff_index = index ;
                index ++ ;
                if( contigd.scaff_id != scaff_id )
                    contigd.scaff_id = scaff_id ;
            }
        }

        void ScaffInfo::PrintScaff(  std::ostream &ost ) const
        {
            ost<<">scaffold "<<scaff_id<<'\n';
            for(const auto & i : a_scaff)
            {
                ost<<i.ToString()<<'\n';
            }
        }

        void ScaffInfoHelper::PrintAllScaff(std::ostream &ost ) const
        {
            for( const auto & pair :all_scaff )
            {
                pair.second.PrintScaff(ost);
            }
        }

        void ScaffInfoHelper::LoadAllScaff(  std::istream &ist )
        {
            int id = 0;
            bool have_scaffold = false;
            const std::string header = ">scaffold";
            std::string line;
            while (std::getline(ist, line))
            {
                const auto first = line.find_first_not_of(" \t\r\f\v");
                if (first == std::string::npos)
                    continue;
                if (line[first] == '>')
                {
                    if (line.compare(first, header.size(), header) != 0)
                        FATAL("invalid scaffold header");
                    std::istringstream fields(line.substr(first + header.size()));
                    std::string extra_field;
                    if (!ReadField(fields, id) || (fields >> extra_field))
                        FATAL("invalid scaffold header");
                    all_scaff[id].scaff_id = id;
                    have_scaffold = true;
                }
                else
                {
                    if (!have_scaffold)
                        FATAL("contig record before first scaffold header");
                    ContigDetail tmp;
                    tmp.InitFromString(line);
                    all_scaff[id].a_scaff.push_back(tmp);
                    contig_indexs[tmp.contig_id] = ContigIndex{ id ,int( all_scaff[id].a_scaff.size() -1) } ;
                }
            }
            if (ist.bad() || !ist.eof())
                FATAL("failed to read scaffold info");
        }

        ContigDetail & ScaffInfoHelper::GetContig( unsigned int contig)
        {
            try
            {
                auto index = contig_indexs.at(contig);
                return all_scaff.at(index.scaffold_id).a_scaff.at(index.contig_index);
            }
            catch(...)
            {
                assert(0);
            }
            assert(0);
            static ContigDetail invalid ;
            return invalid ;;
        }
    }
}
