/*
 * API C del motor Mössbauer (para Java vía FFM, C# vía P/Invoke o Python vía ctypes).
 * Todas las estructuras son POD con disposición secuencial. Por ahora solo la versión:
 * el resto se añade a medida que se porta el motor de Interactive_Moss.
 */
#ifndef MOSS_API_H
#define MOSS_API_H

#include <stdint.h>

#if defined(MOSS_STATIC_BUILD)
#  define MOSS_API
#elif defined(_WIN32)
#  ifdef MOSS_BUILDING_DLL
#    define MOSS_API __declspec(dllexport)
#  else
#    define MOSS_API __declspec(dllimport)
#  endif
#else
#  define MOSS_API __attribute__((visibility("default")))
#endif

#ifdef __cplusplus
extern "C" {
#endif

MOSS_API const char* moss_version(void);
MOSS_API const char* moss_last_error(void);

#ifdef __cplusplus
}
#endif

#endif /* MOSS_API_H */
