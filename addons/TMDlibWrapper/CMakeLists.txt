#--- searching for TMDlib
set(TMDlib_DIRS $ENV{TMDlib_DIR} /usr /usr/local)
find_library(TMDlib TMDlib HINTS ${TMDlib_DIRS} PATH_SUFFIXES lib lib64)
find_path(TMDlib_INCLUDE tmdlib/TMDlib.h HINTS ${TMDlib_DIRS} PATH_SUFFIXES include)

if(NOT TMDlib OR NOT TMDlib_INCLUDE)
  return()
endif()

#----- build the object
cepgen_build(CepGenTMDlib
    SOURCES src/*.cpp
    LIBRARIES ${TMDlib}
    INCLUDES ${CMAKE_CURRENT_SOURCE_DIR} ${TMDlib_INCLUDE} ${TMDlib_INCLUDE}/tmdlib
    COMPONENT tmdlib)
cpack_add_component(tmdlib
    DISPLAY_NAME "CepGen TMDlib wrappers library"
    DESCRIPTION "Collection of CepGen wrappers to the TMDlib transverse-momentum-dependent PDFs library"
    DEPENDS lib)
