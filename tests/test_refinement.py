from automated_homology_modeller.refinement import (
    _openmm_platform_candidates,
    _openmm_platform_properties,
)


def test_openmm_auto_prefers_gpu_with_cpu_fallback():
    config = {
        "tools": {
            "openmm": {
                "platform": "auto",
                "platform_priority": ["CUDA", "OpenCL", "CPU"],
                "device_index": "1",
                "precision": "mixed",
            }
        }
    }

    assert _openmm_platform_candidates(config) == ["CUDA", "OpenCL", "CPU"]
    assert _openmm_platform_properties("CUDA", config) == {
        "DeviceIndex": "1",
        "Precision": "mixed",
    }
    assert _openmm_platform_properties("OpenCL", config) == {"Precision": "mixed"}


def test_openmm_explicit_platform_disables_fallback():
    config = {"tools": {"openmm": {"platform": "CPU", "cpu_threads": 8}}}

    assert _openmm_platform_candidates(config) == ["CPU"]
    assert _openmm_platform_properties("CPU", config) == {"Threads": "8"}
