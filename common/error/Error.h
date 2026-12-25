#ifndef __COMMON_ERROR_H__
#define __COMMON_ERROR_H__

#include <cassert>
#include <cstdlib>
#include <iostream>
#ifdef TGS_NO_STAGE_MAIN
#include <sstream>
#include <stdexcept>
#define FATAL(msg) do { std::ostringstream message; message << msg; throw std::runtime_error(message.str()); } while (false)
#else
#define FATAL( msg ) \
    {\
        std::cerr<<"FATAL : "<<msg<<std::endl;\
        std::exit(EXIT_FAILURE);\
    }
#endif

#define WARN( msg ) \
    {\
        std::cerr<<"WARN: "<<msg<<std::endl;\
    }
#endif //__COMMON_ERROR_H__
