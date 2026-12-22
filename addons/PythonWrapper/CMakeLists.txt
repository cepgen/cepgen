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

#----- build the pybind11 Python binding module
pybind11_add_module(pycepgen NO_EXTRAS src/PythonWrapper.cpp src/Types.cpp)
target_link_libraries(pycepgen PRIVATE CepGen)
set_target_properties(pycepgen PROPERTIES CXX_VISIBILITY_PRESET default VISIBILITY_INLINES_HIDDEN OFF)
target_include_directories(pycepgen PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
install(TARGETS pycepgen DESTINATION ${CMAKE_INSTALL_LIBDIR} COMPONENT python)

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
            src/Types.cpp
            src/Utils.cpp
    TESTS ${tests}
    LIBRARIES ${Python_LIBRARIES}
    INCLUDES ${CMAKE_CURRENT_SOURCE_DIR} ${Python_INCLUDE_DIRS} ${pybind11_INCLUDE_DIRS}
    COMPONENT python)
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
  # Python-defined processes (rely on the pycepgen module for their base class)
  add_executable(python_process test/processes/python_process.cc)
  target_link_libraries(python_process PRIVATE CepGen CepGenPython)
  add_dependencies(python_process pycepgen CepGenProcesses)
  add_test(NAME python_process COMMAND python_process WORKING_DIRECTORY ${PROJECT_BINARY_DIR})
  set_property(TEST python_process PROPERTY ENVIRONMENT "CEPGEN_PATH=${PROJECT_SOURCE_DIR}")
endif()
