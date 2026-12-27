# CMake generated Testfile for 
# Source directory: /home/ruijing/M2/HPC/boris_cpp
# Build directory: /home/ruijing/M2/HPC/boris_cpp/build
# 
# This file includes the relevant testing commands required for 
# testing this directory and lists subdirectories to be tested as well.
add_test([=[test_01_boris_pusher]=] "/home/ruijing/.venv/bin/python3" "-m" "nbconvert" "--to" "notebook" "--execute" "--stdout" "/home/ruijing/M2/HPC/boris_cpp/tests/test_01_boris_pusher.ipynb")
set_tests_properties([=[test_01_boris_pusher]=] PROPERTIES  ENVIRONMENT "BORIS_MODULE_DIR=/home/ruijing/M2/HPC/boris_cpp/build" _BACKTRACE_TRIPLES "/home/ruijing/M2/HPC/boris_cpp/CMakeLists.txt;36;add_test;/home/ruijing/M2/HPC/boris_cpp/CMakeLists.txt;0;")
add_test([=[test_02_grid_field_push]=] "/home/ruijing/.venv/bin/python3" "-m" "nbconvert" "--to" "notebook" "--execute" "--stdout" "/home/ruijing/M2/HPC/boris_cpp/tests/test_02_grid_field_push.ipynb")
set_tests_properties([=[test_02_grid_field_push]=] PROPERTIES  ENVIRONMENT "BORIS_MODULE_DIR=/home/ruijing/M2/HPC/boris_cpp/build" _BACKTRACE_TRIPLES "/home/ruijing/M2/HPC/boris_cpp/CMakeLists.txt;36;add_test;/home/ruijing/M2/HPC/boris_cpp/CMakeLists.txt;0;")
add_test([=[test_03_cic]=] "/home/ruijing/.venv/bin/python3" "-m" "nbconvert" "--to" "notebook" "--execute" "--stdout" "/home/ruijing/M2/HPC/boris_cpp/tests/test_03_cic.ipynb")
set_tests_properties([=[test_03_cic]=] PROPERTIES  ENVIRONMENT "BORIS_MODULE_DIR=/home/ruijing/M2/HPC/boris_cpp/build" _BACKTRACE_TRIPLES "/home/ruijing/M2/HPC/boris_cpp/CMakeLists.txt;36;add_test;/home/ruijing/M2/HPC/boris_cpp/CMakeLists.txt;0;")
add_test([=[test_04_prediction_first]=] "/home/ruijing/.venv/bin/python3" "-m" "nbconvert" "--to" "notebook" "--execute" "--stdout" "/home/ruijing/M2/HPC/boris_cpp/tests/test_04_prediction_first.ipynb")
set_tests_properties([=[test_04_prediction_first]=] PROPERTIES  ENVIRONMENT "BORIS_MODULE_DIR=/home/ruijing/M2/HPC/boris_cpp/build" _BACKTRACE_TRIPLES "/home/ruijing/M2/HPC/boris_cpp/CMakeLists.txt;36;add_test;/home/ruijing/M2/HPC/boris_cpp/CMakeLists.txt;0;")
add_test([=[test_05_prediction_second]=] "/home/ruijing/.venv/bin/python3" "-m" "nbconvert" "--to" "notebook" "--execute" "--stdout" "/home/ruijing/M2/HPC/boris_cpp/tests/test_05_prediction_second.ipynb")
set_tests_properties([=[test_05_prediction_second]=] PROPERTIES  ENVIRONMENT "BORIS_MODULE_DIR=/home/ruijing/M2/HPC/boris_cpp/build" _BACKTRACE_TRIPLES "/home/ruijing/M2/HPC/boris_cpp/CMakeLists.txt;36;add_test;/home/ruijing/M2/HPC/boris_cpp/CMakeLists.txt;0;")
add_test([=[test_06_correction]=] "/home/ruijing/.venv/bin/python3" "-m" "nbconvert" "--to" "notebook" "--execute" "--stdout" "/home/ruijing/M2/HPC/boris_cpp/tests/test_06_correction.ipynb")
set_tests_properties([=[test_06_correction]=] PROPERTIES  ENVIRONMENT "BORIS_MODULE_DIR=/home/ruijing/M2/HPC/boris_cpp/build" _BACKTRACE_TRIPLES "/home/ruijing/M2/HPC/boris_cpp/CMakeLists.txt;36;add_test;/home/ruijing/M2/HPC/boris_cpp/CMakeLists.txt;0;")
add_test([=[test_07_uniform_plasma_setup]=] "/home/ruijing/.venv/bin/python3" "-m" "nbconvert" "--to" "notebook" "--execute" "--stdout" "/home/ruijing/M2/HPC/boris_cpp/tests/test_07_uniform_plasma_setup.ipynb")
set_tests_properties([=[test_07_uniform_plasma_setup]=] PROPERTIES  ENVIRONMENT "BORIS_MODULE_DIR=/home/ruijing/M2/HPC/boris_cpp/build" _BACKTRACE_TRIPLES "/home/ruijing/M2/HPC/boris_cpp/CMakeLists.txt;36;add_test;/home/ruijing/M2/HPC/boris_cpp/CMakeLists.txt;0;")
add_test([=[test_yee_simulation]=] "/home/ruijing/.venv/bin/python3" "/home/ruijing/M2/HPC/boris_cpp/tests/test_yee.py")
set_tests_properties([=[test_yee_simulation]=] PROPERTIES  ENVIRONMENT "BORIS_MODULE_DIR=/home/ruijing/M2/HPC/boris_cpp/build" _BACKTRACE_TRIPLES "/home/ruijing/M2/HPC/boris_cpp/CMakeLists.txt;44;add_test;/home/ruijing/M2/HPC/boris_cpp/CMakeLists.txt;0;")
add_test([=[test_08_magnetic_pulse_diffusion]=] "/home/ruijing/.venv/bin/python3" "/home/ruijing/M2/HPC/boris_cpp/tests/test_08_magnetic_pulse_diffusion.py")
set_tests_properties([=[test_08_magnetic_pulse_diffusion]=] PROPERTIES  ENVIRONMENT "BORIS_MODULE_DIR=/home/ruijing/M2/HPC/boris_cpp/build" _BACKTRACE_TRIPLES "/home/ruijing/M2/HPC/boris_cpp/CMakeLists.txt;50;add_test;/home/ruijing/M2/HPC/boris_cpp/CMakeLists.txt;0;")
