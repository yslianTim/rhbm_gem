add_library(rhbm_gem)
target_compile_features(rhbm_gem PUBLIC cxx_std_20)

set(RHBM_GEM_COMMAND_SOURCES
    core/command/RHBMTestCommand.cpp
    core/command/detail/RHBMTestPlotting.cpp
    core/command/MapSimulationCommand.cpp
    core/command/detail/MapSimulation.cpp
    core/command/detail/SimulationManifest.cpp
    core/command/PotentialJointCommand.cpp
    core/command/PotentialRhbmCommand.cpp
    core/command/QScoreCommand.cpp
    core/command/detail/PotentialAnalysis.cpp
    core/command/ElementPredictionCommand.cpp
    core/command/detail/ClassificationOutput.cpp
    core/command/detail/CoordinateSensitivity.cpp
    core/command/detail/SensitivityStatistics.cpp
    core/command/ElementModelTrainingCommand.cpp
    core/command/PotentialDisplayCommand.cpp
    core/command/ResultDumpCommand.cpp
)

set(RHBM_GEM_EXPERIMENTAL_SOURCES
    core/command/MapVisualizationCommand.cpp
    core/command/PositionEstimationCommand.cpp
)

target_sources(rhbm_gem PRIVATE
    # core
    core/estimator/EstimatorTester.cpp
    core/estimator/joint_component/Numerics.cpp
    core/estimator/joint_component/TiledDerivative.cpp
    core/estimator/joint_component/LocalConditioning.cpp
    core/estimator/joint_component/ConstrainedAcLeastSquares.cpp
    core/estimator/joint_component/CompactSvd.cpp
    core/estimator/joint_component/ActiveSetBoundedLM.cpp
    core/estimator/joint_component/WidthCalibration.cpp
    core/estimator/joint_component/ResourceWork.cpp
    core/estimator/joint_component/StructuralPartition.cpp
    core/estimator/joint_component/GaussSeidelBcd.cpp
    core/estimator/joint_component/ProfileLmSearch.cpp
    core/estimator/joint_component/ComponentPartition.cpp
    core/estimator/joint_component/ComponentOrchestration.cpp
    core/estimator/joint_component/ComponentAssembly.cpp
    core/estimator/joint_component/TargetEvidence.cpp
    core/estimator/joint_component/JointComponentEstimator.cpp
    core/estimator/joint_component/BufferExpansion.cpp
    core/estimator/GaussianEstimator.cpp
    core/estimator/joint_component/JointCliProgressReporter.cpp
    core/estimator/PotentialFittingWorkflow.cpp
    core/estimator/InitialStage.cpp
    core/estimator/GroupingStage.cpp
    core/estimator/joint_component/ContributorReconstruction.cpp
    core/estimator/joint_component/PostFitPeeling.cpp
    core/estimator/joint_component/OriginalJointGrid.cpp
    core/estimator/gaussian_fit/PreparedLocalGaussianFit.cpp
    core/sampling/MapSampler.cpp
    core/estimator/joint_component/PostJointQScore.cpp
    core/features/RobustShellContrast.cpp
    core/classifier/ClassificationFeatures.cpp
    core/classifier/ClassificationEvaluation.cpp
    core/classifier/ClassificationModelTrainer.cpp
    core/classifier/ClassificationProvenance.cpp
    core/features/JointSignalFeatures.cpp
    core/features/LocalGeometry.cpp
    core/classifier/FittedClassificationModel.cpp
    core/classifier/ElementClassifier.cpp
    core/features/FeatureScaler.cpp
    core/classifier/KnnClassifier.cpp
    core/classifier/OpenSetRejection.cpp
    core/QScoreHelper.cpp
    core/TestDataFactory.cpp
    core/command/CommandSystem.cpp
    core/painter/AtomPainter.cpp
    core/painter/CollectivePainter.cpp
    core/painter/ComparisonPainter.cpp
    core/painter/DemoPainter.cpp
    core/painter/GausPainter.cpp
    core/painter/SignalPainter.cpp
    core/painter/detail/PotentialPlotBuilder.cpp
    core/painter/detail/CollectivePlotData.cpp
    core/painter/detail/GroupPlotData.cpp
    core/painter/detail/SignalPlotData.cpp
    ${RHBM_GEM_COMMAND_SOURCES}

    # data
    data/detail/AtomClassifier.cpp
    data/detail/JointStageAdapter.cpp
    data/detail/PostJointQScoreValidation.cpp
    data/detail/PostJointLocalValidation.cpp
    data/object/AtomLocalPotentialView.cpp
    data/object/AtomObject.cpp
    data/io/JointAnalysisFileIO.cpp
    data/io/detail/BoostJson.cpp
    data/io/detail/JointResultJson.cpp
    data/io/QScoreStorage.cpp
    data/io/detail/StageResultJson.cpp
    data/io/DataRepository.cpp
    data/io/ModelMapFileIO.cpp
    data/io/JointGeometry.cpp
    data/io/file/ModelImportState.cpp
    data/object/BondObject.cpp
    data/object/ChemicalComponentEntry.cpp
    data/object/ModelAnalysisEditor.cpp
    data/object/ModelAnalysisView.cpp
    data/detail/ModelDerivedState.cpp
    data/detail/ModelObjectParts.cpp
    data/object/MapObject.cpp
    data/detail/ModelAnalysisData.cpp
    data/object/ModelObject.cpp
    data/io/file/CCP4Format.cpp
    data/io/file/CifFormat.cpp
    data/io/file/MapHelper.cpp
    data/io/file/MrcFormat.cpp
    data/io/file/PdbFormat.cpp
    data/io/sqlite/ModelObjectStorage.cpp

    # utils
    utils/domain/AtomKeySystem.cpp
    utils/domain/AtomSelector.cpp
    utils/domain/BondKeySystem.cpp
    utils/domain/ChemicalDataHelper.cpp
    utils/domain/ComponentHelper.cpp
    utils/domain/ComponentKeySystem.cpp
    utils/domain/FilePathHelper.cpp
    utils/domain/FileFingerprint.cpp
    utils/domain/LocalPainter.cpp
    utils/domain/Logger.cpp
    utils/domain/ROOTHelper.cpp
    utils/domain/SampleFilter.cpp
    utils/math/ElectricPotential.cpp
    utils/math/GaussianModel3D.cpp
    utils/math/GridSampler.cpp
    utils/math/SphereSampler.cpp
    utils/hrl/LocalPotentialSeries.cpp
    utils/hrl/RHBMTrainer.cpp
    utils/hrl/RHBMHelper.cpp
    utils/hrl/LinearizationService.cpp
)

if(RHBM_GEM_ENABLE_EXPERIMENTAL_FEATURE)
    target_sources(rhbm_gem PRIVATE
        ${RHBM_GEM_EXPERIMENTAL_SOURCES}
    )
endif()

if(RHBM_GEM_DEP_PROVIDER STREQUAL "FETCH")
    target_sources(rhbm_gem PRIVATE
        "${RHBM_GEM_SQLITE3_SOURCE_DIR}/sqlite3.c"
    )
endif()

target_include_directories(rhbm_gem PUBLIC
    "$<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>"
    "$<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>"
)
target_include_directories(rhbm_gem PRIVATE
    "${CMAKE_CURRENT_SOURCE_DIR}"
    "${CMAKE_CURRENT_SOURCE_DIR}/core"
    "${CMAKE_CURRENT_SOURCE_DIR}/data"
    "${CMAKE_CURRENT_SOURCE_DIR}/utils"
)

target_link_libraries(rhbm_gem PUBLIC rhbm_gem_dependencies)
target_link_libraries(rhbm_gem PRIVATE "$<BUILD_INTERFACE:CompilerFlags>" ${CMAKE_DL_LIBS} ${RHBM_GEM_QUADMATH_LIBRARY})
set(_classification_model_dir "${CMAKE_INSTALL_DATADIR}/${PROJECT_NAME}/models")
set(_classification_model "${PROJECT_SOURCE_DIR}/resources/models/element_prediction_v14.json")
configure_file("${_classification_model}"
    "${PROJECT_BINARY_DIR}/share/${PROJECT_NAME}/models/element_prediction_v14.json" COPYONLY)
install(FILES "${_classification_model}" DESTINATION "${_classification_model_dir}")
file(GENERATE OUTPUT "${PROJECT_BINARY_DIR}/generated/$<CONFIG>/ClassificationModelResource.hpp"
    CONTENT "#define RHBM_GEM_CLASSIFICATION_MODEL_DIR R\"(${_classification_model_dir})\"\n")
set(_sensitivity_helper "${PROJECT_SOURCE_DIR}/resources/tools/element_sensitivity.py")
configure_file("${_sensitivity_helper}" "${PROJECT_BINARY_DIR}/share/${PROJECT_NAME}/element_sensitivity.py" COPYONLY)
install(FILES "${_sensitivity_helper}" DESTINATION "${CMAKE_INSTALL_DATADIR}/${PROJECT_NAME}")
include(SimulationBuildInfo)

if(WIN32 AND BUILD_SHARED_LIBS)
    set_target_properties(rhbm_gem PROPERTIES WINDOWS_EXPORT_ALL_SYMBOLS ON)
endif()
rhbm_gem_apply_library_install_rpath(rhbm_gem)

if(RHBM_GEM_ENABLE_EXPERIMENTAL_FEATURE)
    target_compile_definitions(rhbm_gem PUBLIC RHBM_GEM_ENABLE_EXPERIMENTAL_FEATURE)
endif()
install(
    TARGETS rhbm_gem rhbm_gem_dependencies
    EXPORT RHBM_GEMTargets
    RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}"
    LIBRARY DESTINATION "${CMAKE_INSTALL_LIBDIR}"
    ARCHIVE DESTINATION "${CMAKE_INSTALL_LIBDIR}"
)

# Avoid target-directory collisions on case-insensitive filesystems
# (e.g. `rhbm_gem` library vs `RHBM_GEM` executable).
set(MAIN_EXEC_TARGET rhbm_gem_cli)
add_executable(${MAIN_EXEC_TARGET} main.cpp)
set_target_properties(${MAIN_EXEC_TARGET} PROPERTIES
    OUTPUT_NAME "${PROJECT_DISPLAY_NAME}"
)
target_link_libraries(${MAIN_EXEC_TARGET} PRIVATE
    rhbm_gem
    CompilerFlags
)
target_include_directories(${MAIN_EXEC_TARGET} PRIVATE "${PROJECT_BINARY_DIR}")
rhbm_gem_apply_executable_install_rpath(${MAIN_EXEC_TARGET})

add_executable(rhbm_gem_geometry geometry_main.cpp)
set_target_properties(rhbm_gem_geometry PROPERTIES OUTPUT_NAME "${PROJECT_DISPLAY_NAME}-geometry")
target_link_libraries(rhbm_gem_geometry PRIVATE rhbm_gem CompilerFlags)
rhbm_gem_apply_executable_install_rpath(rhbm_gem_geometry)
add_dependencies(${MAIN_EXEC_TARGET} rhbm_gem_geometry)

install(
    TARGETS ${MAIN_EXEC_TARGET} rhbm_gem_geometry
    RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}"
)

if(BUILD_PYTHON_BINDINGS)
    add_subdirectory(python)
endif()
