// Prueba de la biblioteca compartida (libmossengine) a través de su API C, como la usará C#:
// solo los símbolos exportados, los datos buscados junto a la biblioteca y varios hilos a la vez.
#include "moss/moss_api.h"

#include <cstdio>
#include <cstring>
#include <string>
#include <thread>
#include <vector>

static int g_fail = 0;
static void check(bool ok, const char* name) {
    std::printf("[%s] %s\n", ok ? " OK " : "FAIL", name);
    if (!ok) ++g_fail;
}

int main() {
    check(std::strlen(moss_version()) > 0, "moss_version");
    check(moss_create("/no/existe") == nullptr && std::strlen(moss_last_error()) > 0, "moss_create con datos que no existen: NULL y error");
    void* h = moss_create(nullptr);   // busca data/ junto a la biblioteca
    check(h != nullptr, "moss_create(NULL) encuentra los datos junto a la biblioteca");
    if (!h) { std::printf("%s\n", moss_last_error()); return 1; }
    std::printf("     datos: %s\n", moss_data_dir(h));

    char* r = moss_request(h, R"({"id": 3, "command": "version"})");
    check(r && std::strstr(r, "\"ok\":true") && std::strstr(r, "\"id\":3"), "moss_request: version");
    moss_free(r);
    r = moss_request(h, "{esto no es JSON");
    check(r && std::strstr(r, "\"ok\":false"), "moss_request: JSON mal formado da un error, no un fallo");
    moss_free(r);

    // Varios hilos a la vez: espectros y una sesión cada uno
    std::vector<std::thread> pool;
    std::vector<int> ok(8, 0);
    for (int t = 0; t < 8; ++t)
        pool.emplace_back([&, t] {
            const std::string field = std::to_string(30 + t);
            const std::string model = R"({"isotope":"Fe57","velocity":{"min":-10,"max":10,"channels":256},"layers":[{"material":"Fe","thickness":1000,"sites":[{"magnetic_field":)" + field + R"(,"isotropic":true}]}]})";
            char* s = moss_request(h, (R"({"command":"spectrum",)" + model.substr(1)).c_str());
            char* o = moss_request(h, (R"({"command":"session_open","model":)" + model + "}").c_str());
            ok[size_t(t)] = s && o && std::strstr(s, "\"ok\":true") && std::strstr(o, "\"ok\":true");
            moss_free(s);
            moss_free(o);
        });
    for (auto& th : pool) th.join();
    int all = 1;
    for (int v : ok) all &= v;
    check(all, "8 hilos a la vez (spectrum y session_open)");

    moss_destroy(h);
    std::printf("\n%s\n", g_fail ? "FALLOS" : "API C correcta");
    return g_fail ? 1 : 0;
}
