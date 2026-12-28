#----- searching for Python

set(Python_LIBRARIES)
set(Python_INCLUDE_DIRS)
find_package(Python COMPONENTS Interpreter Development)
if(NOT Python_FOUND)
  message(WARNING "Python interpreter+development packages were not found")
  return()
endif()

message(NOTICE "Python v${Python_VERSION} found")
if(${Python_VERSION_MAJOR} VERSION_GREATER_EQUAL 3)
  set(tests test/*.cc)
endif()

find_package(pybind11 CONFIG QUIET)
if(NOT pybind11_FOUND)
  message(WARNING "pybind11 was not found, the Python wrapper will not be built")
  return()
endif()

#----- installation directory of the Python module, relative to the installation prefix unless absolute
set(CEPGEN_INSTALL_PYTHONDIR "" CACHE STRING
    "Installation directory for the Python module (default: <libdir>/pythonX.Y/site-packages)")
if(NOT CEPGEN_INSTALL_PYTHONDIR)
  set(CEPGEN_INSTALL_PYTHONDIR
      "${CMAKE_INSTALL_LIBDIR}/python${Python_VERSION_MAJOR}.${Python_VERSION_MINOR}/site-packages")
endif()
cmake_path(ABSOLUTE_PATH CEPGEN_INSTALL_PYTHONDIR BASE_DIRECTORY "${CMAKE_INSTALL_PREFIX}" NORMALIZE
           OUTPUT_VARIABLE full_pythondir)
cmake_path(RELATIVE_PATH CMAKE_INSTALL_FULL_LIBDIR BASE_DIRECTORY "${full_pythondir}"
           OUTPUT_VARIABLE pythondir_to_libdir)
if(APPLE)
  set(rpath_origin "@loader_path")
else()
  set(rpath_origin "$ORIGIN")
endif()

#----- build the Python bindings once, for both the pybind11 module and the embedded interpreter
add_library(CepGenPythonBindings OBJECT src/PythonWrapper.cpp src/Types.cpp)
set_target_properties(CepGenPythonBindings PROPERTIES POSITION_INDEPENDENT_CODE ON)
target_link_libraries(CepGenPythonBindings PRIVATE CepGen pybind11::module)
target_include_directories(CepGenPythonBindings PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})

#----- build the pybind11 Python binding module
pybind11_add_module(pycepgen NO_EXTRAS $<TARGET_OBJECTS:CepGenPythonBindings>)
set_target_properties(pycepgen PROPERTIES LINKER_LANGUAGE CXX)
target_link_libraries(pycepgen PRIVATE CepGen)
set_target_properties(pycepgen PROPERTIES CXX_VISIBILITY_PRESET default VISIBILITY_INLINES_HIDDEN OFF)
# the module is not installed along with the core library
set_target_properties(pycepgen PROPERTIES INSTALL_RPATH
  "${rpath_origin}/${pythondir_to_libdir};${CMAKE_INSTALL_RPATH}")
target_include_directories(pycepgen PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
install(TARGETS pycepgen DESTINATION "${CEPGEN_INSTALL_PYTHONDIR}" COMPONENT python)

#----- build the object
enable_testing()
cepgen_build(CepGenPython
    SOURCES src/CardHandler.cpp
            src/ConfigWriter.cpp
            src/DocumentationGenerator.cpp
            src/Environment.cpp
            src/Error.cpp
            src/FactorisedProcess.cpp
            src/Functional.cpp
            src/Integrator.cpp
            src/Utils.cpp
    TESTS ${tests}
    LIBRARIES ${Python_LIBRARIES}
    INCLUDES ${CMAKE_CURRENT_SOURCE_DIR} ${Python_INCLUDE_DIRS} ${pybind11_INCLUDE_DIRS}
    COMPONENT python)
target_sources(CepGenPython PRIVATE $<TARGET_OBJECTS:CepGenPythonBindings>)
install(DIRECTORY CepGenPython
    DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
    COMPONENT python)
install(DIRECTORY ${PROJECT_SOURCE_DIR}/python
    DESTINATION ${CMAKE_INSTALL_DATAROOTDIR}/CepGen
    COMPONENT python
    FILES_MATCHING PATTERN "*.py"
    PATTERN "*.pyc" EXCLUDE)

# Python description of modules
if(CMAKE_BUILD_UTILS)
  set(MODULES_DESCRIPTOR "${PROJECT_BINARY_DIR}/bin/cepgenDescribeModules")
  set(MODULES_OUTPUT ${PROJECT_BINARY_DIR}/python_modules)
  add_custom_target(CepGenPythonModules ALL
    DEPENDS ${MODULES_DESCRIPTOR}
    COMMENT "Generation of Python modules descriptions")
  add_dependencies(CepGenPythonModules CepGenPython)  # the 'python' documentation generator is defined there
  add_custom_command(TARGET CepGenPythonModules POST_BUILD
    COMMAND ${CMAKE_COMMAND}
      -DMODULE_DOC_EXE=${MODULES_DESCRIPTOR}
      -DMODULE_DOC_OUTPUT=${MODULES_OUTPUT}
      -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/GenerateModulesDocs.cmake
    WORKING_DIRECTORY ${PROJECT_BINARY_DIR})  # where CepGenAddOns.txt is looked for
  install(DIRECTORY ${MODULES_OUTPUT}
    DESTINATION ${CMAKE_INSTALL_DATAROOTDIR}/CepGen
    COMPONENT python
    FILES_MATCHING PATTERN "*.py"
    PATTERN "__pycache__" EXCLUDE)
endif()

cepgen_test_declare_unstable(python_particle_mod)

# Python tests
if(CMAKE_BUILD_TESTS)
  add_test(NAME pycepgen_module
    COMMAND ${Python_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test/pycepgen_module.py)
  set_property(TEST pycepgen_module PROPERTY ENVIRONMENT
    "CEPGEN_PATH=${PROJECT_SOURCE_DIR};PYTHONPATH=$<TARGET_FILE_DIR:pycepgen>")
  # tests running a full generator: add-ons libraries, CepGenAddOns.txt, and the pycepgen module live there
  set_tests_properties(python_output python_process PROPERTIES WORKING_DIRECTORY ${PROJECT_BINARY_DIR})
endif()
