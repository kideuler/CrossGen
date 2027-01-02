# The viewer as a macOS application, CrossGen.app: its icon, its name in the
# menu bar and the Dock, and STEP and OBJ among the documents the Finder opens
# with it.
#
#     cmake --build build --target Viewer        build/CrossGen.app
#     cmake --build build --target CrossGenApp   build/app/CrossGen.app, with every library inside
#
# The first is for the machine it was built on. It finds CrossGen's libraries
# in the build directory and Qt, OpenCASCADE and ONNX Runtime where they were
# when it was linked, so it opens for as long as they are there. The second is
# the one to keep in /Applications: macdeployqt, which comes with Qt, copies all
# of those into the bundle and points the program at the copies, and signs the
# result, which Apple silicon asks of any program whose load commands were
# changed. Both read ORACLE's selector and SQuadGen's networks from the source
# tree, as every other program built here does.

set(CROSSGEN_BUNDLE_RESOURCES "${CMAKE_CURRENT_LIST_DIR}/../src/viewer/resources")

function(crossgen_macos_bundle target version)
    get_filename_component(resources "${CROSSGEN_BUNDLE_RESOURCES}" ABSOLUTE)
    target_sources(${target} PRIVATE "${resources}/crossgen.icns")
    set_source_files_properties("${resources}/crossgen.icns" PROPERTIES MACOSX_PACKAGE_LOCATION Resources)
    # The identifier is the one QSettings makes of the organisation's domain in
    # ViewerMain.cxx, so that the preferences are filed under the application.
    set_target_properties(${target} PROPERTIES
        MACOSX_BUNDLE ON
        OUTPUT_NAME CrossGen
        MACOSX_BUNDLE_INFO_PLIST "${resources}/Info.plist.in"
        MACOSX_BUNDLE_BUNDLE_NAME CrossGen
        MACOSX_BUNDLE_GUI_IDENTIFIER io.github.kideuler.CrossGen
        MACOSX_BUNDLE_ICON_FILE crossgen
        MACOSX_BUNDLE_SHORT_VERSION_STRING ${version}
        MACOSX_BUNDLE_BUNDLE_VERSION ${version})

    # build/Viewer stays, for scripts and for habit. It is a line of shell and
    # not a link, because macOS looks for the bundle around the path a program
    # was started by, and around a link there is none.
    set(launcher "${CMAKE_BINARY_DIR}/CMakeFiles/${target}-$<CONFIG>.launcher")
    file(GENERATE OUTPUT "${launcher}" CONTENT "#!/bin/sh\nexec \"$<TARGET_FILE:${target}>\" \"$@\"\n")
    add_custom_command(TARGET ${target} POST_BUILD
        COMMAND ${CMAKE_COMMAND} -E copy "${launcher}" "${CMAKE_BINARY_DIR}/${target}"
        COMMAND chmod +x "${CMAKE_BINARY_DIR}/${target}"
        VERBATIM)

    find_program(CROSSGEN_MACDEPLOYQT NAMES macdeployqt macdeployqt6
                 HINTS "${QT6_INSTALL_PREFIX}/${QT6_INSTALL_BINS}")
    if (NOT CROSSGEN_MACDEPLOYQT)
        message(STATUS "No macdeployqt: CrossGen.app is built, but there is no CrossGenApp target to pack it")
        return()
    endif()
    set(packed "${CMAKE_BINARY_DIR}/app/CrossGen.app")
    add_custom_target(CrossGenApp
        COMMAND ${CMAKE_COMMAND} -E remove_directory "${packed}"
        COMMAND ${CMAKE_COMMAND} -E copy_directory "$<TARGET_BUNDLE_DIR:${target}>" "${packed}"
        COMMAND "${CROSSGEN_MACDEPLOYQT}" "${packed}" -verbose=1 -codesign=-
        COMMAND codesign --verify --deep "${packed}"
        COMMENT "Packing ${packed}"
        VERBATIM)
    add_dependencies(CrossGenApp ${target})
endfunction()
