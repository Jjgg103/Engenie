/*
 * API C del motor Mössbauer (C# vía P/Invoke, Java vía FFM, Python vía ctypes).
 *
 * Es la misma interfaz que moss_cli, sin proceso aparte: una petición JSON y una respuesta JSON
 * (docs/protocolo.md). Todas las órdenes ("spectrum", "fit", "analyze", "session_*"…) pasan por
 * moss_request.
 *
 *     void* h = moss_create(NULL);                       // datos: $MOSS_DATA o junto a la biblioteca
 *     char* r = moss_request(h, "{\"command\":\"version\"}");
 *     ...                                                // {"ok":true,"result":{...}}
 *     moss_free(r);
 *     moss_destroy(h);
 *
 * Un motor se puede usar desde varios hilos a la vez (las sesiones del editor están protegidas);
 * cada petición es síncrona. Las cadenas son UTF-8.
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

/* Motor con los datos de data_dir (isotopes.json, materials.json, elements.json, fingerprints.txt,
 * material_physics.json). NULL: $MOSS_DATA o data/, ../data, ../../data, ../../../data junto a la
 * biblioteca. Devuelve NULL si falla (ver moss_last_error). */
MOSS_API void* moss_create(const char* data_dir);
MOSS_API void moss_destroy(void* engine);

/* Respuesta JSON a una petición JSON: {"id", "ok": true, "result"} o {"id", "ok": false, "error"}.
 * Nunca devuelve NULL salvo sin memoria o con engine/request NULL. Hay que liberarla con moss_free. */
MOSS_API char* moss_request(void* engine, const char* request_json);
MOSS_API void moss_free(char* text);

/* Carpeta de datos que usa el motor (válida mientras exista). */
MOSS_API const char* moss_data_dir(void* engine);

/* Último error de moss_create en este hilo ("" si no hay). */
MOSS_API const char* moss_last_error(void);

#ifdef __cplusplus
}
#endif

#endif /* MOSS_API_H */
