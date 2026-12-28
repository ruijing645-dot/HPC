#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "boris/core/grid_utils.hpp"
#include "boris/core/yee_field.hpp"
#include "boris/mechanisms/boris.hpp"
#include "boris/mechanisms/cic.hpp"
#include "boris/simulation/correction.hpp"
#include "boris/simulation/constants.hpp"
#include "boris/simulation/function.hpp"
#include "boris/simulation/field_operators.hpp"
#include "boris/simulation/function.hpp"
#include "boris/simulation/prediction_first.hpp"
#include "boris/simulation/prediction_second.hpp"
#include "boris/simulation/runner.hpp"
#include "boris/simulation/simulation_types.hpp"

namespace py = pybind11;

PYBIND11_MODULE(boris_cpp, module) {
    module.doc() = "1D3V Boris particle pusher with a periodic Yee grid";

    py::class_<boris::Vec3>(module, "Vec3")
        .def(py::init<double, double, double>())
        .def_readwrite("x", &boris::Vec3::x)
        .def_readwrite("y", &boris::Vec3::y)
        .def_readwrite("z", &boris::Vec3::z);

    py::enum_<boris::BoundaryCondition>(module, "BoundaryCondition")
        .value("ABSORBING", boris::BoundaryCondition::Absorbing)
        .value("PERIODIC", boris::BoundaryCondition::Periodic)
        .value("REFLECTING", boris::BoundaryCondition::Reflecting);

    py::class_<boris::Particle>(module, "Particle")
        .def(py::init<boris::Vec3, boris::Vec3, double, double>())
        .def_readwrite("position", &boris::Particle::position)
        .def_readwrite("velocity", &boris::Particle::velocity)
        .def_readwrite("charge", &boris::Particle::charge)
        .def_readwrite("mass", &boris::Particle::mass)
        .def_readwrite("alive", &boris::Particle::alive);

    py::class_<boris::UniformMesh>(module, "UniformMesh")
        .def(py::init<boris::Vec3, boris::Vec3, std::array<int, 3>, boris::Vec3, boris::Vec3,
                      boris::BoundaryCondition>(),
             py::arg("origin"), py::arg("extent"), py::arg("cells"),
             py::arg("electric_field"), py::arg("magnetic_field"),
             py::arg("boundary") = boris::BoundaryCondition::Absorbing)
         .def("contains", &boris::UniformMesh::contains)
         .def("electric_field", &boris::UniformMesh::electric_field)
         .def("magnetic_field", &boris::UniformMesh::magnetic_field)
         .def_property_readonly("origin", &boris::UniformMesh::origin)
         .def_property_readonly("extent", &boris::UniformMesh::extent)
         .def_property_readonly("cells", &boris::UniformMesh::cells);

    module.def("push",
               static_cast<void (*)(boris::Particle&, double, const boris::UniformMesh&)>(&boris::push),
               py::arg("particle"), py::arg("dt"), py::arg("mesh"));
    module.def("push",
               static_cast<void (*)(boris::Particle&, double, boris::Vec3, boris::Vec3)>(&boris::push),
               py::arg("particle"), py::arg("dt"), py::arg("electric"), py::arg("magnetic"));
    module.def("norm", &boris::norm);

    py::class_<boris::YeeGrid>(module, "YeeGrid")
        .def(py::init<boris::Vec3, boris::Vec3, std::array<int, 3>>(), py::arg("origin"),
             py::arg("extent"), py::arg("cells"))
        .def_readonly("origin", &boris::YeeGrid::origin)
        .def_readonly("extent", &boris::YeeGrid::extent)
        .def_readonly("cells", &boris::YeeGrid::cells)
        .def("size", &boris::YeeGrid::size)
        .def("spacing", &boris::YeeGrid::spacing)
        .def("wrap_index", &boris::YeeGrid::wrap_index, py::arg("index"), py::arg("count"))
        .def("index", &boris::YeeGrid::index, py::arg("i"), py::arg("j"), py::arg("k"))
        .def("wrap_position", &boris::YeeGrid::wrap_position, py::arg("position"));
    module.attr("PeriodicGrid") = module.attr("YeeGrid");
    py::class_<boris::CicPointWeight>(module, "CicPointWeight")
        .def_readonly("cell", &boris::CicPointWeight::cell)
        .def_readonly("weight", &boris::CicPointWeight::weight);
    py::class_<boris::YeeField>(module, "YeeField")
        .def(py::init<>())
        .def(py::init<std::size_t>())
        .def_readwrite("x", &boris::YeeField::x)
        .def_readwrite("y", &boris::YeeField::y)
        .def_readwrite("z", &boris::YeeField::z)
        .def("size", &boris::YeeField::size);
    module.def("cic_node_weights", &boris::cic_node_weights, py::arg("grid"), py::arg("position"));
    module.def("cic_weights", &boris::cic_weights, py::arg("grid"), py::arg("position"));
    module.def("interpolate_cic", &boris::interpolate_cic, py::arg("grid"), py::arg("values"),
               py::arg("position"));
    module.def("cic_weights_at", &boris::cic_weights_at, py::arg("grid"), py::arg("position"),
               py::arg("offset_x"));
    module.def("interpolate_electric_cic", &boris::interpolate_electric_cic, py::arg("grid"),
               py::arg("electric"), py::arg("position"));
    module.def("interpolate_magnetic_cic", &boris::interpolate_magnetic_cic, py::arg("grid"),
               py::arg("magnetic"), py::arg("position"));
    module.def("curl_electric_to_magnetic", &boris::curl_electric_to_magnetic,
               py::arg("grid"), py::arg("electric"));
    module.def("curl_magnetic_to_electric", &boris::curl_magnetic_to_electric,
               py::arg("grid"), py::arg("magnetic"));
    module.def("laplacian_electric_locations", &boris::laplacian_electric_locations,
               py::arg("grid"), py::arg("field"));
    module.def("faraday", &boris::faraday,
               py::arg("grid"), py::arg("magnetic"), py::arg("electric"), py::arg("dt"));
    py::class_<boris::SimulationConstants>(module, "SimulationConstants")
        .def(py::init<double, double, double>(), py::arg("electron_temperature") = 1.0,
             py::arg("resistivity") = 0.0, py::arg("viscosity") = 0.0)
        .def_readwrite("electron_temperature", &boris::SimulationConstants::electron_temperature)
        .def_readwrite("resistivity", &boris::SimulationConstants::resistivity)
        .def_readwrite("viscosity", &boris::SimulationConstants::viscosity);
    module.def("compute_electric", &boris::compute_electric, py::arg("grid"), py::arg("magnetic"),
               py::arg("density"), py::arg("bulk_velocity"),
               py::arg("constants") = boris::default_constants);
    py::class_<boris::PredictionInput>(module, "PredictionInput")
        .def(py::init<>())
        .def_readwrite("electric", &boris::PredictionInput::electric)
        .def_readwrite("magnetic", &boris::PredictionInput::magnetic)
        .def_readwrite("particles", &boris::PredictionInput::particles);
    py::class_<boris::PredictionResult>(module, "PredictionResult")
        .def_readonly("magnetic_next", &boris::PredictionResult::magnetic_next)
        .def_readonly("electric_half", &boris::PredictionResult::electric_half)
        .def_readonly("particles_next", &boris::PredictionResult::particles_next)
        .def_readonly("density_next", &boris::PredictionResult::density_next)
        .def_readonly("bulk_velocity_next", &boris::PredictionResult::bulk_velocity_next);
    module.def("predict_first", &boris::predict_first, py::arg("grid"), py::arg("input"), py::arg("dt"),
               py::arg("constants") = boris::default_constants);
    module.def("predict_second", &boris::predict_second, py::arg("grid"), py::arg("input"),
               py::arg("first"), py::arg("dt"), py::arg("constants") = boris::default_constants);
    py::class_<boris::CorrectionInput>(module, "CorrectionInput")
        .def(py::init<>())
        .def_readwrite("magnetic", &boris::CorrectionInput::magnetic)
        .def_readwrite("electric_half", &boris::CorrectionInput::electric_half)
        .def_readwrite("density", &boris::CorrectionInput::density)
        .def_readwrite("bulk_velocity", &boris::CorrectionInput::bulk_velocity)
        .def_readwrite("electron_pressure_gradient",
                       &boris::CorrectionInput::electron_pressure_gradient);
    py::class_<boris::CorrectionResult>(module, "CorrectionResult")
        .def_readonly("magnetic", &boris::CorrectionResult::magnetic)
        .def_readonly("electric", &boris::CorrectionResult::electric);
    module.def("correct_fields", &boris::correct_fields, py::arg("grid"), py::arg("input"),
               py::arg("dt"), py::arg("eta"), py::arg("nu"));

    py::class_<boris::SimulationState>(module, "SimulationState")
        .def(py::init<>())
        .def_readwrite("electric", &boris::SimulationState::electric)
        .def_readwrite("magnetic", &boris::SimulationState::magnetic)
        .def_readwrite("particles", &boris::SimulationState::particles);
    py::class_<boris::EnergySnapshot>(module, "EnergySnapshot")
        .def_readonly("time", &boris::EnergySnapshot::time)
        .def_readonly("particle_kinetic", &boris::EnergySnapshot::particle_kinetic)
        .def_readonly("electric_field", &boris::EnergySnapshot::electric_field)
        .def_readonly("magnetic_field", &boris::EnergySnapshot::magnetic_field)
        .def_readonly("total", &boris::EnergySnapshot::total);
    py::class_<boris::SimulationResult>(module, "SimulationResult")
        .def_readonly("final_state", &boris::SimulationResult::final_state)
        .def_readonly("energy_history", &boris::SimulationResult::energy_history);
    module.def("calculate_energy", &boris::calculate_energy,
               py::arg("grid"), py::arg("state"), py::arg("time") = 0.0);
    module.def("run_simulation", &boris::run_simulation,
               py::arg("grid"), py::arg("initial_state"), py::arg("steps"), py::arg("dt"),
               py::arg("constants") = boris::default_constants,
               py::call_guard<py::gil_scoped_release>());
}
