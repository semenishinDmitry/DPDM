"""Installed Python entry point and failure-safe result artifacts."""
import csv
import json
import pytest
import dustppd as dp


def test_research_population_api(tmp_path):
    config = tmp_path / "coag.toml"
    config.write_text('''[experiment]
module = "coagulation"
[parameters]
bins = 16
duration_s = 1000.0
outputs = 3
''')
    target = tmp_path / "results"
    dp.run_research(str(config), str(target))
    assert json.loads((target / "summary.json").read_text())["status"] == "success"
    with (target / "diagnostics.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 12
    mass = [float(r["total_mass_gcc"]) for r in rows]
    assert max(mass) / min(mass) - 1 < 1e-12
    with pytest.raises(RuntimeError, match="exists"):
        dp.run_research(str(config), str(target))
    assert len(list(target.glob("metadata.json"))) == 1


def test_profile_options_survive_config_roundtrip():
    config = dp.reference_config(["disk.profile_cubic=true", "disk.reject_extrapolation=true"])
    assert config.profile_cubic and config.reject_extrapolation
    restored = dp.parse_config(config.to_toml())
    assert restored.profile_cubic and restored.reject_extrapolation


def test_unknown_research_parameters_are_rejected(tmp_path):
    config = tmp_path / "bad.toml"
    config.write_text('[experiment]\nmodule="feedback"\n[parameters]\nmisspelled_density=1\n')
    with pytest.raises(ValueError, match="unknown"):
        dp.run_research(str(config), str(tmp_path / "results"))
    assert not (tmp_path / "results").exists()
