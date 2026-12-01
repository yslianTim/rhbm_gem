add_executable(classification_evaluation EXCLUDE_FROM_ALL
    "${PROJECT_SOURCE_DIR}/resources/tools/developer/ClassificationEvaluationMain.cpp")
target_include_directories(classification_evaluation PRIVATE "${PROJECT_SOURCE_DIR}/src")
target_link_libraries(classification_evaluation PRIVATE rhbm_gem CompilerFlags)

add_executable(classification_signal_study EXCLUDE_FROM_ALL
    "${PROJECT_SOURCE_DIR}/resources/tools/developer/SignalStudyMain.cpp")
target_include_directories(classification_signal_study PRIVATE "${PROJECT_SOURCE_DIR}/src")
target_link_libraries(classification_signal_study PRIVATE rhbm_gem CompilerFlags)

add_executable(classification_signal_representation EXCLUDE_FROM_ALL
    "${PROJECT_SOURCE_DIR}/resources/tools/developer/SignalRepresentationStudyMain.cpp")
target_include_directories(classification_signal_representation PRIVATE "${PROJECT_SOURCE_DIR}/src")
target_link_libraries(classification_signal_representation PRIVATE rhbm_gem CompilerFlags)

add_executable(classification_geometry_replay EXCLUDE_FROM_ALL
    "${PROJECT_SOURCE_DIR}/resources/tools/developer/GeometryReplayMain.cpp")
target_include_directories(classification_geometry_replay PRIVATE "${PROJECT_SOURCE_DIR}/src")
target_link_libraries(classification_geometry_replay PRIVATE rhbm_gem CompilerFlags)

add_executable(classification_frozen_signal_study EXCLUDE_FROM_ALL
    "${PROJECT_SOURCE_DIR}/resources/tools/developer/FrozenSignalStudyMain.cpp")
target_include_directories(classification_frozen_signal_study PRIVATE "${PROJECT_SOURCE_DIR}/src")
target_link_libraries(classification_frozen_signal_study PRIVATE rhbm_gem CompilerFlags)

add_executable(classification_conditional_study EXCLUDE_FROM_ALL
    "${PROJECT_SOURCE_DIR}/resources/tools/developer/ConditionalKnnStudyMain.cpp")
target_include_directories(classification_conditional_study PRIVATE "${PROJECT_SOURCE_DIR}/src")
target_link_libraries(classification_conditional_study PRIVATE rhbm_gem CompilerFlags)

if(BUILD_TESTING)
    include(GoogleTest)
    add_subdirectory("${PROJECT_SOURCE_DIR}/tests" "${PROJECT_BINARY_DIR}/tests")

    if(ENABLE_COVERAGE)
        find_program(GCOV_EXECUTABLE NAMES gcov)
        if(NOT GCOV_EXECUTABLE)
            message(FATAL_ERROR "ENABLE_COVERAGE is ON but gcov was not found in PATH")
        endif()

        set(COVERAGE_OUTPUT_DIR "${PROJECT_BINARY_DIR}/coverage")
        add_custom_target(coverage
            COMMAND ${CMAKE_COMMAND}
                -DCOVERAGE_ACTION=clean
                -DCOVERAGE_BUILD_DIR:PATH=${PROJECT_BINARY_DIR}
                -P ${CMAKE_CURRENT_LIST_DIR}/GcovCoverageReport.cmake
            COMMAND ${CMAKE_CTEST_COMMAND} --output-on-failure
            COMMAND ${CMAKE_COMMAND}
                -DCOVERAGE_ACTION=report
                -DCOVERAGE_BUILD_DIR:PATH=${PROJECT_BINARY_DIR}
                -DCOVERAGE_PROJECT_SOURCE_DIR:PATH=${PROJECT_SOURCE_DIR}
                -DCOVERAGE_OUTPUT_DIR:PATH=${COVERAGE_OUTPUT_DIR}
                -DCOVERAGE_INCLUDE_TESTS:BOOL=${COVERAGE_INCLUDE_TESTS}
                -DGCOV_EXECUTABLE:FILEPATH=${GCOV_EXECUTABLE}
                -P ${CMAKE_CURRENT_LIST_DIR}/GcovCoverageReport.cmake
            BYPRODUCTS
                "${COVERAGE_OUTPUT_DIR}/coverage_summary.txt"
                "${COVERAGE_OUTPUT_DIR}/coverage_detail.txt"
            DEPENDS tests_all
            USES_TERMINAL
            COMMENT "Running tests and generating gcov text coverage reports"
        )
    endif()
endif()

add_custom_target(lint_repo
    COMMAND ${CMAKE_COMMAND}
        -DPROJECT_SOURCE_DIR:PATH=${PROJECT_SOURCE_DIR}
        -DPROJECT_BINARY_DIR:PATH=${PROJECT_BINARY_DIR}
        -DRHBM_GEM_GUARD_MODE:STRING=repo
        -P ${PROJECT_SOURCE_DIR}/cmake/RepoGuards.cmake
    USES_TERMINAL
    COMMENT "Running repository lint checks (style/structure/hygiene)"
)

add_custom_target(lint_install_smoke
    COMMAND ${CMAKE_COMMAND}
        -DPROJECT_SOURCE_DIR:PATH=${PROJECT_SOURCE_DIR}
        -DPROJECT_BINARY_DIR:PATH=${PROJECT_BINARY_DIR}
        -DRHBM_GEM_GUARD_MODE:STRING=install_smoke
        -P ${PROJECT_SOURCE_DIR}/cmake/RepoGuards.cmake
    USES_TERMINAL
    COMMENT "Running install consumer smoke test"
)

function(rhbm_gem_add_lint_build_dependencies target_name)
    if(TARGET rhbm_gem)
        add_dependencies(${target_name} rhbm_gem)
    endif()
    if(TARGET rhbm_gem_cli)
        add_dependencies(${target_name} rhbm_gem_cli)
    endif()
    if(TARGET rhbm_gem_module)
        add_dependencies(${target_name} rhbm_gem_module)
    endif()
endfunction()

rhbm_gem_add_lint_build_dependencies(lint_install_smoke)

add_custom_target(lint_all
    DEPENDS
        lint_repo
        lint_install_smoke
)
