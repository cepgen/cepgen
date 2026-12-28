include_directories(${PROJECT_SOURCE_DIR}/CepGen/Process/Fortran)

#--- build the processes matrix elements
file(GLOB proc_sources *.cpp *.f)
if(NOT CMAKE_Fortran_COMPILER)
  list(FILTER proc_sources EXCLUDE REGEX "(\\.f|/ProcessesWrapper\\.cpp)$")  # wrapper only registers Fortran processes
endif()
cepgen_build(CepGenProcesses
        SOURCES ${proc_sources}
        COMPONENT lib)
