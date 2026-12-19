# Compilación cruzada del motor para Windows x64 desde Linux con MinGW-w64 (paquete g++-mingw-w64-x86-64):
#   cmake -S Moss/engine -B Moss/engine/build-win -DCMAKE_TOOLCHAIN_FILE=$PWD/Moss/engine/cmake/mingw-w64.cmake
# Da libmossengine.dll (para C#, renombrarla a mossengine.dll), moss_cli.exe y las pruebas, que se
# pueden ejecutar con wine.
set(CMAKE_SYSTEM_NAME Windows)
set(CMAKE_SYSTEM_PROCESSOR x86_64)
set(CMAKE_CXX_COMPILER x86_64-w64-mingw32-g++)
set(CMAKE_RC_COMPILER x86_64-w64-mingw32-windres)
set(CMAKE_FIND_ROOT_PATH /usr/x86_64-w64-mingw32)
set(CMAKE_FIND_ROOT_PATH_MODE_PROGRAM NEVER)
set(CMAKE_FIND_ROOT_PATH_MODE_LIBRARY ONLY)
set(CMAKE_FIND_ROOT_PATH_MODE_INCLUDE ONLY)
# Sin DLL de MinGW: libstdc++, libgcc y winpthread dentro de cada binario (solo KERNEL32 y msvcrt)
set(CMAKE_EXE_LINKER_FLAGS_INIT "-static -static-libgcc -static-libstdc++")
set(CMAKE_SHARED_LINKER_FLAGS_INIT "-static -static-libgcc -static-libstdc++")
