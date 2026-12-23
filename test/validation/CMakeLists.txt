file(MAKE_DIRECTORY ${CEPGEN_PATH}/validation)

cepgen_test_category(NAME "Validation"
    SOURCES *.cc
    WORKING_DIRECTORY ${CEPGEN_PATH}
    PREPEND validation_)
set_tests_properties(validation_compare_dilepton PROPERTIES DISABLED TRUE)  # do not enable this by default
# run from the same directory as the other validation tests, so that their outputs are collected in ${CEPGEN_PATH}/validation
add_test(NAME validation_compare_dilepton_kt
         COMMAND validation_compare_dilepton --processes "lpair;pptoff<method:0;pptoff<method:1;pptoff<method:2;python" --sqrts 14000 --filename validation/comparison_dilepton_kt_
         WORKING_DIRECTORY ${CEPGEN_PATH})
add_test(NAME validation_compare_dilepton_coll
         COMMAND validation_compare_dilepton --processes "lpair;pptoff<method:0;mg5_aMC;python" --sqrts 14000 --filename validation/comparison_dilepton_coll_ --coll
         WORKING_DIRECTORY ${CEPGEN_PATH})
set_tests_properties(validation_compare_dilepton_kt validation_compare_dilepton_coll
                     PROPERTIES ENVIRONMENT "CEPGEN_PATH=${PROJECT_SOURCE_DIR}")