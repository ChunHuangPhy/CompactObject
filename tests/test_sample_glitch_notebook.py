import ast
import json
from pathlib import Path

import numpy as np


NOTEBOOK = Path(__file__).parents[1] / "Test_Case" / "Sample_glitchBayesian.ipynb"


def _code_cells():
    notebook = json.loads(NOTEBOOK.read_text())
    return [
        "".join(cell["source"])
        for cell in notebook["cells"]
        if cell["cell_type"] == "code"
    ]


def test_every_sampler_cell_defines_max_calls_before_use():
    sampler_cells = [cell for cell in _code_cells() if "sampler.run(" in cell]

    assert sampler_cells
    for cell in sampler_cells:
        assert cell.index("max_calls =") < cell.index("max_ncalls= max_calls")


def test_notebook_does_not_compute_log_likelihood_via_exp():
    notebook_code = "\n".join(_code_cells())

    assert "np.log(1/" not in notebook_code
    assert "prob = -1e101" not in notebook_code


def _samplers_in_notebook_order(tmp_path):
    """Initialize the real samplers without running production inference or plots."""
    namespace = {}
    for cell_index, source in enumerate(_code_cells()):
        tree = ast.parse(source)
        # Plotting and sampler.run use results from a full inference. All model
        # definitions and sampler construction still execute in notebook order.
        if "corner.corner(" in source:
            continue
        tree.body = [
            node
            for node in tree.body
            if not (
                isinstance(node, ast.Assign)
                and any(
                    isinstance(target, ast.Name)
                    and target.id in {"result", "flat_samples"}
                    for target in node.targets
                )
            )
        ]
        has_sampler = "ultranest.ReactiveNestedSampler(" in source
        if has_sampler:
            # Use real UltraNest constructor validation with isolated output.
            # The callbacks and parameter names are taken directly from the cell.
            for node in ast.walk(tree):
                if (
                    isinstance(node, ast.Call)
                    and isinstance(node.func, ast.Attribute)
                    and node.func.attr == "ReactiveNestedSampler"
                ):
                    for keyword in node.keywords:
                        if keyword.arg == "log_dir":
                            keyword.value = ast.Constant(str(tmp_path / str(cell_index)))
            ast.fix_missing_locations(tree)
        exec(compile(tree, str(NOTEBOOK), "exec"), namespace)
        if has_sampler:
            yield namespace["sampler"], list(namespace["parameters"])


def test_all_sampler_callbacks_match_their_parameter_dimensions(tmp_path):
    names = []
    for sampler, parameters in _samplers_in_notebook_order(tmp_path):
        names.append(parameters)
        for coordinate in [0.25, 0.5, 0.75]:
            theta = sampler.transform(np.full((1, len(parameters)), coordinate))
            assert theta.shape == (1, len(parameters))
            assert np.all(np.isfinite(theta))
            assert np.all(np.isfinite(sampler.loglike(theta)))

    assert names == [
        ["k", "nu"],
        ["k", "nu"],
        ["xi", "alpha", "gamma_1", "gamma_2"],
    ]


def test_modified_power_law_sampler_runs_with_four_parameters(tmp_path):
    # Run the final model with a small budget through the actual UltraNest API.
    random_state = np.random.get_state()
    try:
        np.random.seed(144)
        samplers = list(_samplers_in_notebook_order(tmp_path))
        sampler, parameters = samplers[-1]
        assert parameters == ["xi", "alpha", "gamma_1", "gamma_2"]
        result = sampler.run(
            min_num_live_points=16,
            cluster_num_live_points=16,
            max_ncalls=32,
            max_iters=1,
            max_num_improvement_loops=0,
            min_ess=1,
            dlogz=100,
            show_status=False,
            viz_callback=False,
        )
        assert result["samples"].shape[1] == len(parameters)
        assert np.all(np.isfinite(result["samples"]))
        assert np.isfinite(result["maximum_likelihood"]["logl"])
    finally:
        np.random.set_state(random_state)
