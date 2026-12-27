# GenViewer : damm for genScan, a terminal console (FTXUI) with the plots in ROOT canvases
file(GLOB src_files ${CMAKE_CURRENT_SOURCE_DIR}/src/*.cpp)
file(GLOB header_files ${CMAKE_CURRENT_SOURCE_DIR}/include/*.hpp)

list(APPEND ALL_DOC_HEADERS ${header_files})
list(APPEND ALL_DOC_SRC ${src_files})
set(ALL_DOC_HEADERS ${ALL_DOC_HEADERS} PARENT_SCOPE)
set(ALL_DOC_SRC ${ALL_DOC_SRC} PARENT_SCOPE)

# everything but the console and main, so the tests need no terminal
set(core_files ${src_files})
list(REMOVE_ITEM core_files ${CMAKE_CURRENT_SOURCE_DIR}/src/viewermain.cpp ${CMAKE_CURRENT_SOURCE_DIR}/src/Console.cpp)

set(GENVIEWER_ROOT_LIBS ROOT::Core ROOT::RIO ROOT::Hist ROOT::Graf ROOT::Gpad ROOT::Gui ROOT::Net ROOT::MathCore ROOT::Minuit2)

add_library(GenViewerCore STATIC ${core_files})
target_include_directories(GenViewerCore PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
# ROOT_LIBRARIES (root-config --libs) also gives the rpath to ROOT, as for the other executables
target_link_libraries(GenViewerCore PUBLIC GenScanFitters Eigen3::Eigen pugixml ${ROOT_LIBRARIES} ${GENVIEWER_ROOT_LIBS})
# the calibration sources : installed to share/genviewer, the source tree's copy when run from the build
target_compile_definitions(GenViewerCore PRIVATE GENVIEWER_DATA_DIR="${CMAKE_INSTALL_PREFIX}/share/genviewer" GENVIEWER_SOURCE_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/data")

add_executable(GenViewer src/viewermain.cpp src/Console.cpp)
target_link_libraries(GenViewer PRIVATE GenViewerCore ${FTXUI_LIBRARIES})
list(APPEND EXE_LIST GenViewer)

add_executable(GenViewerTest test/viewer_test.cpp)
# CutRegistry (GenScanProcessors) reads the bananas back as a scan would
target_link_libraries(GenViewerTest PRIVATE GenViewerCore GenScanProcessors GenScanUtility)
add_test(NAME GenViewer COMMAND GenViewerTest WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})

set(ALL_TARGETS GenViewerCore GenViewer GenViewerTest)
if( EXTERNAL_DEPS )
	foreach(CURR ${ALL_TARGETS})
		add_dependencies(${CURR} ${EXTERNAL_DEPS})
	endforeach()
endif()
if( USE_SYSTEM_FMT )
	foreach( CURR IN LISTS ALL_TARGETS )
		target_link_libraries(${CURR} PRIVATE fmt::fmt)
	endforeach()
endif()
if( USE_SYSTEM_SPDLOG )
	foreach( CURR IN LISTS ALL_TARGETS )
		target_link_libraries(${CURR} PRIVATE spdlog::spdlog_header_only)
	endforeach()
endif()
if( USE_SYSTEM_BOOST )
	target_link_libraries(GenViewer PRIVATE Boost::program_options)
else()
	target_link_libraries(GenViewer PRIVATE ${BOOST_EXTERNAL_INSTALL_LOCATION}/${CMAKE_INSTALL_LIBDIR}/libboost_program_options.a)
endif()
if(CMAKE_BUILD_TYPE STREQUAL "Debug" OR CMAKE_BUILD_TYPE STREQUAL "RelWithDebInfo")
	foreach( CURR IN LISTS ALL_TARGETS )
		target_compile_definitions(${CURR} PRIVATE DEBUG_MODE)
	endforeach()
endif()

install(TARGETS ${EXE_LIST} DESTINATION bin)
install(FILES data/gamma_sources.txt data/background_lines.txt DESTINATION share/genviewer)
