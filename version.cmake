execute_process(
    COMMAND git describe --tags --always --dirty
    OUTPUT_VARIABLE VERSION
    RESULT_VARIABLE GIT_RESULT
    OUTPUT_STRIP_TRAILING_WHITESPACE
    ERROR_QUIET
)

if(GIT_RESULT EQUAL 0 AND NOT "${VERSION}" STREQUAL "")
    file(WRITE "${OUT_DIR}/version.h.tmp" "#define VERSION \"${VERSION}\"\n")
else()
    file(WRITE "${OUT_DIR}/version.h.tmp" "/* Git version unavailable */\n")
endif()

execute_process(
    COMMAND ${CMAKE_COMMAND} -E copy_if_different
    "${OUT_DIR}/version.h.tmp"
    "${OUT_DIR}/version.h"
)
file(REMOVE "${OUT_DIR}/version.h.tmp")
