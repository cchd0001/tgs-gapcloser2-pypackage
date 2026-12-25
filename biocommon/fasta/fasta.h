#ifndef __BIOCOMMON_FASTA_FASTA_H__
#define __BIOCOMMON_FASTA_FASTA_H__

#include <iostream>
#include <string>
#include <vector>
#include <cassert>

#include "biocommon/seq/seq.h"
#include "common/flags/flags.h"

namespace BGIQD {

    namespace FASTA {

        //struct IFastaHeader
        //{
        //    virtual void Init( const std::string & line ) = 0;

        //    virtual std::string Head() const = 0;

        //    virtual void Reset() = 0 ;
        //};

        struct NormalHead
        {
            std::string head;

            void Init( const std::string & line )
            {
                head = line ;
            }
            std::string Head() const { return head ; }

            void Reset() { head.clear() ;} 
        };

        struct Id_Desc_Head
        {
            std::string Id;

            std::string Desc;

            void Init( const std::string & line ) ;

            std::string Head() const { return ">" + Id +Desc ; }

            void Reset() { Id.clear() ; Desc.clear() ;} 
        };

        struct SOAP2ContigHead 
        {
            unsigned int contigId ;

            int len ;

            float cov;

            int is_tip ;

            void Init( const std::string & line ) ;

            std::string Head() const ;

            void Reset(){ contigId = 0 ; is_tip = 0 ; cov = 0 ; len = 0;  } ;
        };

        struct ScaffSplitGapHead
        {
            int scaff_id ;

            int gap_index ;

            int prev_base_contig;
            int next_base_contig;
            int prev_contig ;
            int next_contig ;

            enum GapType {
                UNKNOW = 0 ,
                PE =1 ,
                PE_TRUNK = 2 ,
                TRUNK = 3
            } gap_type ;

            void Init( const std::string & line ) ;

            std::string Head() const ;

            void Reset(){
                scaff_id = 0 ;
                gap_index = 0 ;
                prev_contig = 0 ;
                next_contig = 0;
                prev_base_contig = 0 ;
                next_base_contig = 0;
                gap_type = GapType::UNKNOW;
            } ;
        };

        template<class T>
            struct Fasta
            {
                typedef T Header;

                FLAGS_INT ;

                ADD_A_FLAG(1,UnSet);
                ADD_A_FLAG(2,Set_head);
                ADD_A_FLAG(3,Set_seq);

                void Reset() 
                {
                    head.Reset();
                    seq.Reset();
                    flags = 0 ;
                    Set_UnSet();
                }

                Header head;
                BGIQD::SEQ::seq seq;
                void AddHead(const std::string & line)
                {
                    Clean_UnSet();
                    Set_Set_head();
                    head.Init(line);
                }

                void AddSeq(const std::string & line )
                {
                    if( Is_UnSet() || ! Is_Set_head() )
                    {
                        assert(0);
                    }
                    Set_Set_seq();
                    seq.AddPartSeq(line);
                }
                bool Is_Setted() const { 
                    return  (!Is_UnSet() )
                        && Is_Set_head() 
                        && Is_Set_seq() ;
                }
            };

        template<class T > 
            struct FastaReader
            {
                typedef T Fasta;

                static bool IsHead(const std::string & line)
                {
                    return ( ! line.empty()) && line[0] == '>' ;
                }

                // Ignore text before the first header and blank (space/tab) lines.
                // Skip empty headers with their sequence, and headers with no sequence.
                // Empty input yields no records. On false, fa is reset.
                static bool LoadNextFasta(std::istream & ist, Fasta & fa)
                {
                    fa.Reset();
                    std::string line;
                    while (ist.good())
                    {
                        // Leave the next header unread, even on non-seekable streams.
                        if (fa.Is_Setted())
                        {
                            const auto next = ist.peek();
                            if (next == '>')
                                return true;
                            if (next == std::istream::traits_type::eof())
                                break;
                        }

                        if (!std::getline(ist, line))
                            break;
                        if (!line.empty() && line.back() == '\r')
                            line.pop_back();

                        if (IsHead(line))
                        {
                            fa.Reset();
                            if (line.find_first_not_of(" \t", 1) != std::string::npos)
                                fa.AddHead(line);
                        }
                        else if (fa.Is_Set_head() && line.find_first_not_of(" \t") != std::string::npos)
                        {
                            fa.AddSeq(line);
                        }
                    }
                    // A successful final getline may set eofbit without setting failbit.
                    if (fa.Is_Setted() && !ist.fail())
                        return true;
                    fa.Reset();
                    return false;
                }

                static void LoadAllFasta(std::istream & ist, std::vector<Fasta> & buffer)
                {
                    Fasta fa;
                    while (LoadNextFasta(ist, fa))
                        buffer.push_back(fa);
                }
            };
    }
}

#endif //__BIOCOMMON_FASTA_FASTA_H__
