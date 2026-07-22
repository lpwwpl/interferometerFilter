cmake_minimum_required(VERSION 3.16)

project(InterferometerFilterQt VERSION 2.0.1 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

add_library(interferometer_filter_core STATIC
    src/filter_core.cpp
    src/filter_core.h
)
target_include_directories(interferometer_filter_core PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/src)
set_target_properties(interferometer_filter_core PROPERTIES POSITION_INDEPENDENT_CODE ON)

# GCC/MinGW 8 and earlier require an explicit filesystem support library.
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND CMAKE_CXX_COMPILER_VERSION VERSION_LESS 9.0)
    target_link_libraries(interferometer_filter_core PUBLIC stdc++fs)
endif()

add_executable(interferometer_filter_cli
    src/cli_main.cpp
)
target_link_libraries(interferometer_filter_cli PRIVATE interferometer_filter_core)

option(BUILD_QT_GUI "Build the Qt 5 desktop GUI" ON)
if(BUILD_QT_GUI)
    # Qt 5 does not provide qt_standard_project_setup() or qt_add_executable().
    # AUTOMOC is required because several classes contain Q_OBJECT.
    set(CMAKE_AUTOMOC ON)
    set(CMAKE_AUTOUIC ON)
    set(CMAKE_AUTORCC ON)

    find_package(Qt5 5.12 REQUIRED COMPONENTS Widgets)

    add_executable(InterferometerFilterQt
        src/main.cpp
        src/main_window.cpp
        src/main_window.h
        src/processing_types.h
        src/processing_worker.cpp
        src/processing_worker.h
        src/result_tab.cpp
        src/result_tab.h
        src/surface_view.cpp
        src/surface_view.h
        src/plot_view.cpp
        src/plot_view.h
    )
    target_link_libraries(InterferometerFilterQt PRIVATE
        Qt5::Widgets
        interferometer_filter_core
    )

    if(MSVC)
        target_compile_options(InterferometerFilterQt PRIVATE /utf-8)
        target_compile_options(interferometer_filter_core PRIVATE /utf-8)
        target_compile_options(interferometer_filter_cli PRIVATE /utf-8)
    endif()

    set_target_properties(InterferometerFilterQt PROPERTIES
        WIN32_EXECUTABLE TRUE
        MACOSX_BUNDLE TRUE
        MACOSX_BUNDLE_BUNDLE_NAME "Interferometer Filter"
        MACOSX_BUNDLE_GUI_IDENTIFIER "com.opticalmetrology.interferometerfilter"
    )

    install(TARGETS InterferometerFilterQt
        BUNDLE DESTINATION .
        RUNTIME DESTINATION bin
    )
endif()

install(TARGETS interferometer_filter_cli RUNTIME DESTINATION bin)
