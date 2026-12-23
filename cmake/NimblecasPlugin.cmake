# NimblecasPlugin.cmake — Loosely coupled DI Port & Dynamic Plugin helpers.
# @author Olumuyiwa Oluwasanmi
#
# Mirrors sensen's port-interface / shared-plugin decoupling pattern:
#   - nimblecas_add_port: defines a thin C++23 port interface module that may
#     only import leaf value-type modules (std, nimblecas.core, nimblecas.plugin,
#     and explicitly allowlisted leaf modules). Heavy/unstable hubs are forbidden
#     at configure time so consumers never inherit cascading rebuilds.
#   - nimblecas_add_plugin: defines a SHARED dynamically loaded DI plugin (.so /
#     .dylib / .dll) that implements one or more port interfaces and announces
#     them with static nimblecas::PluginRegistration objects.

include_guard(GLOBAL)

function(nimblecas_check_port_imports target_name)
  cmake_parse_arguments(ARG "" "" "SOURCES;ALLOWED_IMPORTS" ${ARGN})

  set(_always_allowed "std" "nimblecas.core" "nimblecas.plugin")
  set(_allowed ${_always_allowed} ${ARG_ALLOWED_IMPORTS})

  foreach(_src IN LISTS ARG_SOURCES)
    if(IS_ABSOLUTE "${_src}")
      set(_abs_src "${_src}")
    else()
      set(_abs_src "${CMAKE_CURRENT_SOURCE_DIR}/${_src}")
    endif()
    if(NOT EXISTS "${_abs_src}")
      message(FATAL_ERROR "nimblecas_check_port_imports(${target_name}): missing source ${_abs_src}")
    endif()

    file(STRINGS "${_abs_src}" _lines ENCODING UTF-8)
    foreach(_line IN LISTS _lines)
      string(STRIP "${_line}" _trimmed)
      # Ignore comments
      if(_trimmed MATCHES "^//")
        continue()
      endif()
      # Match `import foo.bar;` or `export import foo.bar;`
      if(_trimmed MATCHES "^(export[ \t]+)?import[ \t]+([A-Za-z0-9_.]+)[ \t]*;")
        set(_imp "${CMAKE_MATCH_2}")
        list(FIND _allowed "${_imp}" _idx)
        if(_idx EQUAL -1)
          message(FATAL_ERROR
            "Port import hygiene violation in ${target_name} (${_src}): "
            "port interface imports '${_imp}', which is not in ALLOWED_IMPORTS (${_allowed}). "
            "Ports must remain thin, dependency-light interfaces.")
        endif()
      endif()
    endforeach()
  endforeach()
endfunction()

function(nimblecas_add_port target_name)
  cmake_parse_arguments(ARG "" "" "SOURCES;LIBS;ALLOWED_IMPORTS" ${ARGN})

  if(NOT ARG_SOURCES)
    message(FATAL_ERROR "nimblecas_add_port(${target_name}): SOURCES is required")
  endif()

  nimblecas_check_port_imports(${target_name}
    SOURCES ${ARG_SOURCES}
    ALLOWED_IMPORTS ${ARG_ALLOWED_IMPORTS}
  )

  add_library(${target_name} ${NIMBLECAS_MODULE_LINK_TYPE})
  target_sources(${target_name}
    PUBLIC
      FILE_SET CXX_MODULES FILES ${ARG_SOURCES}
  )
  target_link_libraries(${target_name}
    PUBLIC
      std_module
      nimblecas_core
      nimblecas_plugin
      ${ARG_LIBS}
  )
endfunction()

# A library that gets the implementation of a port from nimblecas::service<Port>(): it compiles against the port alone, and
# the plugin is built with it, so that it is there when a program runs.
function(nimblecas_use_service target_name port plugin)
  target_link_libraries(${target_name} PRIVATE ${port} nimblecas_plugin)
  add_dependencies(${target_name} ${plugin})
endfunction()

function(nimblecas_add_plugin target_name)
  cmake_parse_arguments(ARG "" "OUTPUT_NAME" "SOURCES;MODULE_SOURCES;LIBS" ${ARGN})

  if(NOT ARG_SOURCES AND NOT ARG_MODULE_SOURCES)
    message(FATAL_ERROR "nimblecas_add_plugin(${target_name}): SOURCES or MODULE_SOURCES is required")
  endif()

  add_library(${target_name} SHARED ${ARG_SOURCES})
  if(ARG_MODULE_SOURCES)
    target_sources(${target_name}
      PUBLIC
        FILE_SET CXX_MODULES FILES ${ARG_MODULE_SOURCES}
    )
  endif()

  target_link_libraries(${target_name}
    PRIVATE
      std_module
      nimblecas_core
      nimblecas_plugin
      ${ARG_LIBS}
  )

  if(ARG_OUTPUT_NAME)
    set_target_properties(${target_name} PROPERTIES OUTPUT_NAME "${ARG_OUTPUT_NAME}")
  endif()

  # Where service() finds them: in `plugins`, and on Windows beside the programs, because the system searches there.
  set_target_properties(${target_name} PROPERTIES
    CXX_VISIBILITY_PRESET hidden
    VISIBILITY_INLINES_HIDDEN ON
    LIBRARY_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/plugins"
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}"
  )
endfunction()
