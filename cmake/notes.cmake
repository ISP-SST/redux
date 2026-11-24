find_program(PDFLATEX_EXECUTABLE pdflatex)
if(PDFLATEX_EXECUTABLE)

    set(NOTES_DIR ${CMAKE_CURRENT_BINARY_DIR}/doc)
    file(MAKE_DIRECTORY ${NOTES_DIR})

    add_custom_target( notes
                        COMMAND ${PDFLATEX_EXECUTABLE} -interaction=nonstopmode -output-directory=${NOTES_DIR} ${RDX_DIR}/doc/notes.tex
                        COMMAND ${PDFLATEX_EXECUTABLE} -interaction=nonstopmode -output-directory=${NOTES_DIR} ${RDX_DIR}/doc/notes.tex
                        WORKING_DIRECTORY ${RDX_DIR}/doc
                        COMMENT "Building doc/notes.pdf (conventions & derivations)" VERBATIM )

endif()
