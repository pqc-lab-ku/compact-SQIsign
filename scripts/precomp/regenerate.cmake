if(NOT SAGE OR NOT EXISTS "${SAGE}")
    message(FATAL_ERROR "Regenerating precomputation requires SageMath 10.5 or later")
endif()

set(ENV{PYTHONPATH} "${CMAKE_CURRENT_LIST_DIR}:$ENV{PYTHONPATH}")
set(ENV{PYTHONDONTWRITEBYTECODE} "1")
foreach(script IN ITEMS
        precompute_torsion_constants
        precompute_quaternion_constants
        precompute_sizes
        precompute_quaternion_data
        precompute_endomorphism_action
        ec_params
        precompute_hd_splitting
        precompute_E0_basis
        precompute_manifest)
    execute_process(COMMAND "${SAGE}" "${CMAKE_CURRENT_LIST_DIR}/${script}.sage" RESULT_VARIABLE status)
    if(NOT status STREQUAL "0")
        message(FATAL_ERROR "${script}.sage failed (${status})")
    endif()
endforeach()
