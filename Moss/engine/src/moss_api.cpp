#include "moss/moss_api.h"

#include "moss/engine.hpp"

#include <string>

namespace {
thread_local std::string g_error;
}

extern "C" {

MOSS_API const char* moss_version(void) { return moss::Engine::version(); }
MOSS_API const char* moss_last_error(void) { return g_error.c_str(); }

}
