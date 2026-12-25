#include "logfilter.h"
#include <iostream>

namespace BGIQD{
namespace LOG {

    logfilter &logfilter::singleton()
    {
        static logfilter instance;
        return instance;
    }

    void logfilter::get(const std::string module, BGIQD::LOG::loglevel level,
                        logger &ret, std::ostream *sink)
    {
        ret.ost = sink ? sink : &std::cerr;
        ret.theme.reset(new detaillog(module, levelname(level)));
    }
}
}
