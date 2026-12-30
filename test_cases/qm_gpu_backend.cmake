# GPU backend of the native-QM GPU tests: cuda (default of the scripts) or, in a build with USE_SYCL and without USE_CUDA, sycl.
# Included at the end of a test directory. Claude Generated (Dec 2026).
if(USE_SYCL AND NOT USE_CUDA)
    get_property(_qm_tests DIRECTORY PROPERTY TESTS)
    foreach(_t ${_qm_tests})
        set_property(TEST ${_t} APPEND PROPERTY ENVIRONMENT CURCUMA_TEST_GPU=sycl)
    endforeach()
endif()
