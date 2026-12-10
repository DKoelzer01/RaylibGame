# (#2251) game.exe must export NvOptimusEnablement and AmdPowerXpressRequestHighPerformance (src/space/main.cpp): the
# hybrid-GPU drivers look them up in the exe's export table to pick the discrete GPU. A linker that dropped them (or a
# move into a static library whose member nobody references) would put laptops back on the integrated GPU silently.
# Run after the link: cmake -DOBJDUMP=<objdump> -DEXE=<game.exe> -P check_gpu_exports.cmake
execute_process(COMMAND "${OBJDUMP}" -p "${EXE}" OUTPUT_VARIABLE dump RESULT_VARIABLE rc)
if(NOT rc EQUAL 0)
    message(FATAL_ERROR "check_gpu_exports: objdump -p ${EXE} failed (${rc})")
endif()
foreach(sym NvOptimusEnablement AmdPowerXpressRequestHighPerformance)
    string(REGEX MATCH "[ \t]${sym}\r?\n" hit "${dump}")
    if(NOT hit)
        message(FATAL_ERROR "check_gpu_exports: ${EXE} does not export ${sym} (#2251): hybrid-GPU laptops would run it on the integrated GPU")
    endif()
endforeach()
