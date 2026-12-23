if(TARGET GTest::gtest_main)
    set(GTEST_MAIN_TARGET GTest::gtest_main)
else()
    set(GTEST_MAIN_TARGET gtest_main)
endif()

add_custom_target(tests_all)

function(rhbm_gem_collect_gtest_patterns out_var)
    set(patterns)

    foreach(source IN LISTS ARGN)
        set(source_path "${CMAKE_CURRENT_LIST_DIR}/${source}")
        if(NOT EXISTS "${source_path}")
            message(FATAL_ERROR "Missing test source for pattern extraction: ${source}")
        endif()

        file(STRINGS "${source_path}" test_macro_lines
            REGEX "^[ \t]*(TYPED_)?TEST(_F|_P)?\\("
        )

        foreach(test_line IN LISTS test_macro_lines)
            string(REGEX REPLACE
                "^[ \t]*(TYPED_)?TEST(_F|_P)?\\(([A-Za-z_][A-Za-z0-9_]*)[ \t]*,.*"
                "\\3"
                suite_name
                "${test_line}"
            )
            if(NOT suite_name STREQUAL test_line)
                if(test_line MATCHES "^[ \t]*TYPED_TEST\\(")
                    list(APPEND patterns "*${suite_name}/*.*")
                else()
                    list(APPEND patterns "*${suite_name}.*")
                endif()
            endif()
        endforeach()
    endforeach()

    list(REMOVE_DUPLICATES patterns)
    set(${out_var} "${patterns}" PARENT_SCOPE)
endfunction()

function(add_rhbm_gtest_group test_name)
    set(options)
    set(oneValueArgs DOMAIN)
    set(multiValueArgs INTENTS SOURCES)
    cmake_parse_arguments(ARG "${options}" "${oneValueArgs}" "${multiValueArgs}" ${ARGN})

    if(NOT ARG_DOMAIN)
        message(FATAL_ERROR "add_rhbm_gtest_group requires DOMAIN for ${test_name}")
    endif()
    if(NOT ARG_SOURCES)
        message(FATAL_ERROR "add_rhbm_gtest_group requires SOURCES for ${test_name}")
    endif()

    rhbm_gem_collect_gtest_patterns(test_patterns ${ARG_SOURCES})
    if(NOT test_patterns)
        message(FATAL_ERROR "No GoogleTest suites found for ${test_name}")
    endif()
    list(JOIN test_patterns ":" gtest_filter)

    add_test(
        NAME ${test_name}
        COMMAND $<TARGET_FILE:rhbm_tests>
            --gtest_color=yes
            --gtest_filter=${gtest_filter}
    )

    set(test_labels "domain:${ARG_DOMAIN}")
    list(APPEND test_labels "core")
    foreach(intent IN LISTS ARG_INTENTS)
        list(APPEND test_labels "intent:${intent}")
    endforeach()
    set_tests_properties(
        ${test_name}
        PROPERTIES LABELS "${test_labels}"
    )
endfunction()

set(CORE_COMMAND_TEST_SOURCES
    core/command/CommandRunnerLifecycle_test.cpp
    core/command/CommandValidationHelpers_test.cpp
    core/command/ElementPredictionCommand_test.cpp
    core/command/CoordinateSensitivity_test.cpp
    core/command/CommandScenarios_test.cpp
    core/command/MapSimulation_test.cpp
)

set(CORE_SAMPLER_TEST_SOURCES
    core/MapSampler_test.cpp
    core/MapInterpolation_test.cpp
)

set(CORE_QSCORE_TEST_SOURCES
    core/QScoreHelper_test.cpp
    core/PostJointQScore_test.cpp
)

set(CORE_ESTIMATOR_TEST_SOURCES
    core/EstimatorTester_test.cpp
    core/TestDataFactory_test.cpp
)

set(CORE_CONTRACT_TEST_SOURCES
    core/contract/CommandCatalog_test.cpp
    core/contract/CommandExecutionContract_test.cpp
    core/contract/DocumentationLayout_test.cpp
)

set(DATA_RUNTIME_TEST_SOURCES
    data/DataObjectAssemblySpatialQuery_test.cpp
    data/DataObjectFileIO_test.cpp
    data/DataObjectMapBehavior_test.cpp
    data/DataObjectModelAnalysis_test.cpp
    data/DataObjectPrecisionContract_test.cpp
    data/DataObjectImportRegression_test.cpp
    data/RHBMTypes_test.cpp
    data/LocalPotentialSeries_test.cpp
)

set(DATA_SCHEMA_TEST_SOURCES
    data/DataObjectPersistence_test.cpp
    data/DataObjectSchemaLifecycle_test.cpp
    data/DataObjectSchemaValidation_test.cpp
)

set(UTILS_ALGORITHM_TEST_SOURCES
    utils/algorithm/KDTreeAlgorithm_test.cpp
)

set(UTILS_MATH_TEST_SOURCES
    utils/math/ArrayHelper_test.cpp
    utils/math/EigenValidation_test.cpp
    utils/math/EigenHelper_test.cpp
    utils/math/ElectricPotential_test.cpp
    utils/math/GaussianModel3D_test.cpp
    utils/math/NumericValidation_test.cpp
    utils/math/GridSampler_test.cpp
    utils/math/SphereSampler_test.cpp
)

set(UTILS_DOMAIN_TEST_SOURCES
    utils/domain/AtomSelector_test.cpp
    utils/domain/ChemicalDataHelper_test.cpp
    utils/domain/ChimeraXHelper_test.cpp
    utils/domain/ComponentHelper_test.cpp
    utils/domain/FilePathHelper_test.cpp
    utils/domain/LoggerLevelBehavior_test.cpp
    utils/domain/LoggerOutput_test.cpp
    utils/domain/LoggerProgressTimer_test.cpp
    utils/domain/LocalPainter_test.cpp
    utils/domain/ROOTHelper_test.cpp
    utils/domain/SampleFilter_test.cpp
    utils/domain/StringHelperFormatting_test.cpp
    utils/domain/StringHelperParsing_test.cpp
    utils/domain/StringHelperTokenization_test.cpp
)

set(UTILS_HRL_TEST_SOURCES
    utils/hrl/GaussianEstimationTypes_test.cpp
    utils/hrl/LinearizationService_test.cpp
    utils/hrl/RHBMTrainer_test.cpp
    utils/hrl/RHBMHelper_test.cpp
    utils/hrl/MDPDERegression_test.cpp
)

set(JOINT_COMPONENT_CONTRACT_TEST_SOURCES
    core/joint_component/BufferExpansion_test.cpp
    core/joint_component/BlockCoordinate_test.cpp
    core/joint_component/Search_test.cpp
    core/joint_component/Observation_test.cpp
    core/joint_component/CompactAssessment_test.cpp
    core/joint_component/Components_test.cpp
    core/joint_component/ContributorReconstruction_test.cpp
    core/joint_component/PureHaloSupportExclusion_test.cpp
)

set(JOINT_COMPONENT_WORKFLOW_TEST_SOURCES
    core/joint_component/InitialStageSampling_test.cpp
    core/joint_component/Runtime_test.cpp
    core/joint_component/Progress_test.cpp
    core/joint_component/PartialSelection_test.cpp
    core/joint_component/TargetEvidence_test.cpp
)

set(JOINT_COMPONENT_NUMERICAL_TEST_SOURCES
    core/joint_component/InitialStage_test.cpp
    core/joint_component/GaussSeidelBcd_test.cpp
    core/joint_component/LocalConditioning_test.cpp
    core/joint_component/Numerics_test.cpp
    core/joint_component/WidthCalibration_test.cpp
    core/joint_component/ActiveSetBoundedLM_test.cpp
)

set(JOINT_COMPONENT_TEST_SOURCES
    ${JOINT_COMPONENT_CONTRACT_TEST_SOURCES}
    ${JOINT_COMPONENT_WORKFLOW_TEST_SOURCES}
    ${JOINT_COMPONENT_NUMERICAL_TEST_SOURCES}
)

set(INTEGRATION_COMMAND_TEST_SOURCES
    integration/CommandApiPipeline_test.cpp
)

set(CLASSIFICATION_TEST_SOURCES
    core/classifier/ClassificationEvaluation_test.cpp
    core/classifier/ClassificationFeatures_test.cpp
    core/classifier/FittedClassificationModel_test.cpp
    core/classifier/ElementClassifier_test.cpp
    core/classifier/KnnClassifier_test.cpp
)

set(CORE_FEATURES_TEST_SOURCES
    core/features/FeatureScaler_test.cpp
    core/features/JointModelResponse_test.cpp
    core/features/JointSignalFeatures_test.cpp
    core/painter/CollectivePlotData_test.cpp
    core/painter/GroupPlotData_test.cpp
)

set(RHBM_GEM_ALL_GTEST_SOURCES
    ${CORE_COMMAND_TEST_SOURCES}
    ${CLASSIFICATION_TEST_SOURCES}
    ${CORE_FEATURES_TEST_SOURCES}
    ${CORE_ESTIMATOR_TEST_SOURCES}
    ${CORE_QSCORE_TEST_SOURCES}
    ${CORE_SAMPLER_TEST_SOURCES}
    ${CORE_CONTRACT_TEST_SOURCES}
    ${DATA_RUNTIME_TEST_SOURCES}
    ${DATA_SCHEMA_TEST_SOURCES}
    ${UTILS_ALGORITHM_TEST_SOURCES}
    ${UTILS_MATH_TEST_SOURCES}
    ${UTILS_DOMAIN_TEST_SOURCES}
    ${UTILS_HRL_TEST_SOURCES}
    ${JOINT_COMPONENT_TEST_SOURCES}
    ${INTEGRATION_COMMAND_TEST_SOURCES}
)

get_target_property(_rhbm_gem_sources rhbm_gem SOURCES)
set(_rhbm_gem_test_sources)
foreach(_source IN LISTS _rhbm_gem_sources)
    if(IS_ABSOLUTE "${_source}")
        list(APPEND _rhbm_gem_test_sources "${_source}")
    else()
        list(APPEND _rhbm_gem_test_sources "${PROJECT_SOURCE_DIR}/src/${_source}")
    endif()
endforeach()

add_library(rhbm_gem_test STATIC
    ${_rhbm_gem_test_sources}
)
foreach(_property IN ITEMS
    COMPILE_FEATURES INTERFACE_COMPILE_FEATURES
    COMPILE_DEFINITIONS INTERFACE_COMPILE_DEFINITIONS
    INCLUDE_DIRECTORIES INTERFACE_INCLUDE_DIRECTORIES
    SYSTEM_INCLUDE_DIRECTORIES INTERFACE_SYSTEM_INCLUDE_DIRECTORIES
    COMPILE_OPTIONS INTERFACE_COMPILE_OPTIONS
    POSITION_INDEPENDENT_CODE)
    get_target_property(_value rhbm_gem ${_property})
    if(DEFINED _value AND NOT _value MATCHES "-NOTFOUND$")
        set_property(TARGET rhbm_gem_test PROPERTY ${_property} "${_value}")
    endif()
endforeach()
target_link_libraries(rhbm_gem_test PUBLIC rhbm_gem_dependencies PRIVATE CompilerFlags ${CMAKE_DL_LIBS} ${RHBM_GEM_QUADMATH_LIBRARY})
target_compile_definitions(rhbm_gem_test PUBLIC RHBM_GEM_TEST_INSTRUMENTATION)

add_executable(rhbm_tests ${RHBM_GEM_ALL_GTEST_SOURCES})
set_target_properties(rhbm_tests PROPERTIES
    OUTPUT_NAME "${PROJECT_DISPLAY_NAME}-TEST"
)
target_link_libraries(rhbm_tests PRIVATE
    rhbm_gem_test
    CompilerFlags
    ${GTEST_MAIN_TARGET}
)
target_include_directories(rhbm_tests PRIVATE
    "${PROJECT_BINARY_DIR}"
    "${PROJECT_SOURCE_DIR}/src"
    "${PROJECT_SOURCE_DIR}/src/core"
    "${PROJECT_SOURCE_DIR}/src/data"
    "${PROJECT_SOURCE_DIR}/tests"
)

add_dependencies(tests_all rhbm_tests)

# Private header checks and shared test-only helpers compile into the test executable.
target_sources(rhbm_tests PRIVATE
    core/GaussianEstimatorHeaderSmoke.cpp
    core/MapSamplerHeaderSmoke.cpp
    support/JointBcdDiagnostic.cpp
    support/JointSyntheticWorkload.cpp
    support/JointBlockCoordinate.cpp
    support/JointTestGeometry.cpp support/JointTestNumerics.cpp support/JointDenseReference.cpp
    support/JointTestContext.cpp support/JointComponentChecks.cpp
    support/JointHaloObservationExclusion.cpp)

add_rhbm_gtest_group(rhbm_tests_joint_component_contract
    DOMAIN core INTENTS algorithm contract SOURCES ${JOINT_COMPONENT_CONTRACT_TEST_SOURCES})
set_tests_properties(rhbm_tests_joint_component_contract PROPERTIES
    LABELS "core;domain:core;intent:algorithm;intent:contract;joint:contract" TIMEOUT 180
    ENVIRONMENT "OMP_NUM_THREADS=1")

add_rhbm_gtest_group(rhbm_tests_joint_component_workflow
    DOMAIN core INTENTS algorithm SOURCES ${JOINT_COMPONENT_WORKFLOW_TEST_SOURCES})
set_tests_properties(rhbm_tests_joint_component_workflow PROPERTIES
    LABELS "core;domain:core;intent:algorithm;joint:workflow" TIMEOUT 180
    ENVIRONMENT "OMP_NUM_THREADS=1")

add_rhbm_gtest_group(rhbm_tests_joint_component_numerical
    DOMAIN core INTENTS algorithm SOURCES ${JOINT_COMPONENT_NUMERICAL_TEST_SOURCES})
set_tests_properties(rhbm_tests_joint_component_numerical PROPERTIES
    LABELS "core;domain:core;intent:algorithm;joint:numerical" TIMEOUT 180
    ENVIRONMENT "OMP_NUM_THREADS=1")

# The unoptimized 300-atom replay fixture needs more time than Release.
if(CMAKE_BUILD_TYPE STREQUAL "Debug")
    set_tests_properties(rhbm_tests_joint_component_numerical PROPERTIES TIMEOUT 900)
endif()

set(joint_persistence_test_patterns
    DataObjectPersistenceTest.JointCurrentSchemaV29*
    DataObjectPersistenceTest.JointResultsRoundTripCopyClearAndReplaceAtomically
    DataObjectPersistenceTest.JointSolverProvenanceRoundTripsAndMissingFieldIsRejected
    DataObjectPersistenceTest.BcdFailureEvidenceAndSweepCountsRoundTrip
    DataObjectPersistenceTest.CurrentBcdSolverProvenanceRoundTrips
    DataObjectPersistenceTest.MalformedCurrentSolverProvenanceIsRejected
    DataObjectPersistenceTest.BcdSolverProvenanceRejectsLegacyMixedAndIncompleteContracts
    DataObjectPersistenceTest.JointContributorSubsetRoundTripsAndRejectsForeignOrHydrogenIds
    DataObjectPersistenceTest.JointCodecRejectsMalformedMappingsAndPreservesMissingValues
    DataObjectPersistenceTest.JointMetadataRejectsInvalidValuesAndOldDocumentsWithoutWrites
    DataObjectPersistenceTest.JointSelectionMetadataValidationAndCsvRoles
    DataObjectPersistenceTest.JointNeutralRoundTripPreservesCurrentJointAndStageResults
    DataObjectPersistenceTest.StageResultJsonV12OnlyAcceptsCurrentRoundTrip
    DataObjectPersistenceTest.CanonicalNativeDiagnosticsAndMissingStatesRoundTripExactly
    DataObjectPersistenceTest.UncertifiedCandidateDiagnosticsRoundTripWithoutEnteringScientificExports
    DataObjectPersistenceTest.CandidateDiagnosticsRejectInvalidOrUntrustedCheckpointParameters
)
list(JOIN joint_persistence_test_patterns ":" joint_persistence_test_filter)
add_test(NAME joint_persistence_contract_test
    COMMAND $<TARGET_FILE:rhbm_tests> --gtest_color=yes --gtest_filter=${joint_persistence_test_filter})
set_tests_properties(joint_persistence_contract_test PROPERTIES
    LABELS "core;domain:data;intent:contract;joint:workflow" TIMEOUT 300
    ENVIRONMENT "OMP_NUM_THREADS=1")

add_rhbm_gtest_group(rhbm_tests_core_command
    DOMAIN core
    INTENTS command validation
    SOURCES ${CORE_COMMAND_TEST_SOURCES}
)
# Map simulation exercises actual two- and four-worker OpenMP teams.
set_tests_properties(rhbm_tests_core_command PROPERTIES
    PROCESSORS 4
    ENVIRONMENT "OMP_NUM_THREADS=1;OMP_THREAD_LIMIT=4;OMP_MAX_ACTIVE_LEVELS=1;OMP_DYNAMIC=FALSE")

add_rhbm_gtest_group(rhbm_tests_classification
    DOMAIN core INTENTS algorithm contract SOURCES ${CLASSIFICATION_TEST_SOURCES})

add_rhbm_gtest_group(rhbm_tests_core_features
    DOMAIN core INTENTS algorithm contract SOURCES ${CORE_FEATURES_TEST_SOURCES})

add_rhbm_gtest_group(rhbm_tests_core_sampler
    DOMAIN core
    INTENTS sampling
    SOURCES ${CORE_SAMPLER_TEST_SOURCES}
)

add_rhbm_gtest_group(rhbm_tests_core_qscore
    DOMAIN core
    INTENTS algorithm
    SOURCES ${CORE_QSCORE_TEST_SOURCES}
)

add_rhbm_gtest_group(rhbm_tests_core_estimator
    DOMAIN core
    INTENTS algorithm
    SOURCES ${CORE_ESTIMATOR_TEST_SOURCES}
)

add_rhbm_gtest_group(rhbm_tests_core_contract
    DOMAIN core
    INTENTS contract
    SOURCES ${CORE_CONTRACT_TEST_SOURCES}
)

add_rhbm_gtest_group(rhbm_tests_data_runtime
    DOMAIN data
    INTENTS io
    SOURCES ${DATA_RUNTIME_TEST_SOURCES}
)

add_rhbm_gtest_group(rhbm_tests_data_schema
    DOMAIN data
    INTENTS schema
    SOURCES ${DATA_SCHEMA_TEST_SOURCES}
)

add_rhbm_gtest_group(rhbm_tests_utils_algorithm
    DOMAIN utils
    INTENTS algorithm
    SOURCES ${UTILS_ALGORITHM_TEST_SOURCES}
)

add_rhbm_gtest_group(rhbm_tests_utils_math
    DOMAIN utils
    INTENTS algorithm
    SOURCES ${UTILS_MATH_TEST_SOURCES}
)

add_rhbm_gtest_group(rhbm_tests_utils_domain
    DOMAIN utils
    INTENTS validation
    SOURCES ${UTILS_DOMAIN_TEST_SOURCES}
)

add_rhbm_gtest_group(rhbm_tests_utils_hrl
    DOMAIN utils
    INTENTS algorithm
    SOURCES ${UTILS_HRL_TEST_SOURCES}
)

# Eigen scope tests intentionally exercise a two-thread setting.
set_tests_properties(rhbm_tests_utils_math rhbm_tests_utils_hrl PROPERTIES
    PROCESSORS 2
    ENVIRONMENT "OMP_NUM_THREADS=2;OMP_THREAD_LIMIT=2")

add_rhbm_gtest_group(rhbm_tests_integration_command
    DOMAIN integration
    INTENTS command
    SOURCES ${INTEGRATION_COMMAND_TEST_SOURCES}
)

if(NOT DEFINED Python_EXECUTABLE OR Python_EXECUTABLE STREQUAL "")
    find_package(Python REQUIRED COMPONENTS Interpreter)
endif()

add_test(NAME gtest_registration_coverage
    COMMAND ${Python_EXECUTABLE} -B ${CMAKE_CURRENT_SOURCE_DIR}/cmake/check_gtest_coverage.py
        --binary $<TARGET_FILE:rhbm_tests>
        --build-dir ${PROJECT_BINARY_DIR}
        --ctest ${CMAKE_CTEST_COMMAND}
        --config=$<CONFIG>)
add_test(NAME gtest_registration_coverage_self_test
    COMMAND ${Python_EXECUTABLE} -B ${CMAKE_CURRENT_SOURCE_DIR}/cmake/check_gtest_coverage_test.py)
set_tests_properties(gtest_registration_coverage gtest_registration_coverage_self_test
    PROPERTIES LABELS "core;domain:integration;intent:contract" TIMEOUT 120)

if(CMAKE_EXPORT_COMPILE_COMMANDS AND CMAKE_GENERATOR MATCHES "Ninja|Makefiles")
    add_test(NAME test_build_isolation
        COMMAND ${Python_EXECUTABLE} -B ${CMAKE_CURRENT_SOURCE_DIR}/cmake/check_build_isolation.py
            ${PROJECT_BINARY_DIR}/compile_commands.json)
    set_tests_properties(test_build_isolation
        PROPERTIES LABELS "core;domain:integration;intent:contract")
endif()

if(DEFINED Python_EXECUTABLE AND NOT Python_EXECUTABLE STREQUAL "")
    add_test(NAME joint_workflow_cli_smoke_test
        COMMAND ${Python_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tests/integration/joint_workflow_cli_smoke.py
            $<TARGET_FILE:rhbm_gem_cli>)
    set_tests_properties(joint_workflow_cli_smoke_test
        PROPERTIES LABELS "core;domain:integration;intent:command;joint:workflow" TIMEOUT 300
        ENVIRONMENT "OMP_NUM_THREADS=1")
    add_test(NAME element_sensitivity_test
        COMMAND ${Python_EXECUTABLE} -B ${PROJECT_SOURCE_DIR}/tests/integration/element_sensitivity_test.py)
    set_tests_properties(element_sensitivity_test PROPERTIES
        LABELS "core;domain:integration;intent:algorithm" SKIP_RETURN_CODE 77 TIMEOUT 120)
    add_test(NAME element_sensitivity_cli_smoke_test
        COMMAND ${Python_EXECUTABLE} -B ${PROJECT_SOURCE_DIR}/tests/integration/element_sensitivity_cli_smoke.py
            $<TARGET_FILE:rhbm_gem_cli>)
    set_tests_properties(element_sensitivity_cli_smoke_test PROPERTIES
        LABELS "core;domain:integration;intent:command" SKIP_RETURN_CODE 77 TIMEOUT 300
        ENVIRONMENT "OMP_NUM_THREADS=1;OMP_THREAD_LIMIT=4")
    add_test(NAME element_model_training_cli_smoke_test
        COMMAND ${Python_EXECUTABLE} ${PROJECT_SOURCE_DIR}/tests/integration/element_model_training_cli_smoke.py
            $<TARGET_FILE:rhbm_gem_cli>)
    set_tests_properties(element_model_training_cli_smoke_test
        PROPERTIES LABELS "core;domain:integration;intent:command" TIMEOUT 300
        ENVIRONMENT "OMP_NUM_THREADS=1")
    add_test(
        NAME command_scaffold_smoke_test
        COMMAND ${Python_EXECUTABLE}
            ${PROJECT_SOURCE_DIR}/tests/integration/command_scaffold_smoke.py
            ${PROJECT_SOURCE_DIR}
    )
    set_tests_properties(
        command_scaffold_smoke_test
        PROPERTIES LABELS "core;domain:integration;intent:contract"
    )
endif()

if(UNIX)
    find_program(BASH_EXECUTABLE NAMES bash)
    if(BASH_EXECUTABLE)
        add_dependencies(tests_all rhbm_gem_geometry)
        add_test(
            NAME cli_quickstart_smoke_test
            COMMAND "${BASH_EXECUTABLE}"
                "${PROJECT_SOURCE_DIR}/tests/integration/cli_quickstart_smoke.sh"
                "${PROJECT_SOURCE_DIR}"
                $<TARGET_FILE:rhbm_gem_geometry>
        )
        set_tests_properties(
            cli_quickstart_smoke_test
            PROPERTIES LABELS "core;domain:integration;intent:command"
        )
    endif()
endif()

if(DEFINED Python_EXECUTABLE)
    add_dependencies(tests_all rhbm_gem_cli)
endif()

if(BUILD_PYTHON_BINDINGS AND TARGET rhbm_gem_module AND DEFINED Python_EXECUTABLE)
    add_dependencies(tests_all rhbm_gem_module)

    function(add_python_integration_test test_name script_name labels)
        add_test(
        NAME ${test_name}
        COMMAND ${CMAKE_COMMAND} -E env
                "PYTHONPATH=$<TARGET_FILE_DIR:rhbm_gem_module>"
                "RHBM_GEM_ENABLE_EXPERIMENTAL_FEATURE=${RHBM_GEM_ENABLE_EXPERIMENTAL_FEATURE}"
                ${Python_EXECUTABLE}
                ${PROJECT_SOURCE_DIR}/tests/integration/${script_name}
        )
        set_tests_properties(
            ${test_name}
            PROPERTIES LABELS "${labels}"
        )
    endfunction()

    add_python_integration_test(
        bindings_runtime_smoke_test
        python_bindings_runtime_smoke.py
        "domain:integration;intent:bindings"
    )
    add_python_integration_test(
        python_examples_smoke_test
        python_examples_smoke.py
        "domain:integration;intent:bindings"
    )
endif()

foreach(_production_target IN ITEMS rhbm_gem rhbm_gem_cli rhbm_gem_geometry)
    get_target_property(_production_sources ${_production_target} SOURCES)
    foreach(_source IN LISTS _production_sources)
        if(_source MATCHES "(^|/)tests/support/")
            message(FATAL_ERROR "Test support source leaked into ${_production_target}: ${_source}")
        endif()
    endforeach()
    get_target_property(_production_definitions ${_production_target} COMPILE_DEFINITIONS)
    if(_production_definitions MATCHES "RHBM_GEM_TEST_INSTRUMENTATION")
        message(FATAL_ERROR "Test instrumentation leaked into ${_production_target}")
    endif()
endforeach()
