"""Regression tests for Commit 1 engineering/infrastructure fixes (C7, C6, outputs, provenance, paper.sig)."""
from __future__ import annotations

import json
from pathlib import Path
from unittest.mock import patch

import pytest

from eht_axion import provenance
from eht_axion.raptor import affinity, jobs, outputs
from scripts.analysis.paper import sig


def test_sig_rounding_rollover_across_power_of_ten():
    assert sig(0.996, 2) == "1.0"
    assert sig(9.996, 3) == "10.0"
    assert sig(99.96, 3) == "100"
    assert sig(0.0996, 2) == "0.10"
    assert sig(-0.996, 2) == "-1.0"


def test_affinity_cgroup_v2_counts_reclaimable_inactive_file(tmp_path):
    cg = tmp_path / "sys_fs_cgroup"
    cg.mkdir()
    (cg / "memory.max").write_text(str(8 * 1024**3))
    (cg / "memory.current").write_text(str(7 * 1024**3))
    (cg / "memory.stat").write_text("anon 1073741824\ninactive_file 5368709120\n")
    meminfo = tmp_path / "meminfo"
    meminfo.write_text("MemAvailable:   16777216 kB\n")
    cgroup_file = tmp_path / "self_cgroup"
    cgroup_file.write_text("0::/\n")

    orig_path = Path

    def fake_path(arg, *rest):
        if arg == "/proc/meminfo":
            return meminfo
        if arg == "/proc/self/cgroup":
            return cgroup_file
        if arg == "/sys/fs/cgroup":
            return cg
        return orig_path(arg, *rest)

    with patch.object(affinity, "Path", side_effect=fake_path):
        # Without inactive_file, remaining=1 GiB < 4.5 GiB raises;
        # with 5 GiB inactive_file, remaining=6 GiB passes.
        affinity.check_memory(1, minimum_per_worker_bytes=int(2.5 * 1024**3))


def test_affinity_cpu_topology_respects_thread_siblings_list(tmp_path):
    for cpu, sib in [(0, "0,4"), (1, "1,5"), (2, "2,6"), (3, "3,7"), (4, "0,4"), (5, "1,5")]:
        topo = tmp_path / f"cpu{cpu}" / "topology"
        topo.mkdir(parents=True)
        (topo / "physical_package_id").write_text("0\n")
        # Simulate multi-die repeating core_id=0 across two distinct physical cores (0 and 2)
        (topo / "core_id").write_text(f"{cpu % 2}\n")
        (topo / "thread_siblings_list").write_text(f"{sib}\n")

    with patch.object(affinity, "TOPOLOGY", tmp_path), \
         patch.object(affinity, "available_cpus", return_value=[0, 1, 2, 3, 4, 5]), \
         patch("shutil.which", return_value="/usr/bin/taskset"):
        sets = affinity.allocate_cpu_sets(2, 2, mode="physical")
        assert sets == [[0, 1], [2, 3]]


def test_jobs_kill_group_skips_already_reaped_process():
    class FakeProc:
        pid = 999999
        def poll(self):
            return 0
        def wait(self):
            raise AssertionError("wait should not be called on already reaped process")

    with patch("os.killpg") as killpg:
        jobs._kill_group(FakeProc())
        killpg.assert_not_called()


def test_jobs_cancel_is_idempotent():
    reg = jobs._Processes()
    calls = []
    class LiveProc:
        pid = 12345
        def poll(self):
            return None
        def wait(self):
            return 0

    reg.processes.add(LiveProc())
    with patch.object(jobs, "_kill_group", side_effect=lambda p: calls.append(p.pid)):
        reg.cancel(KeyboardInterrupt("first"))
        reg.cancel(KeyboardInterrupt("second"))
    assert calls == [12345]


def test_outputs_allows_symlinked_parent_above_directory(tmp_path):
    real_root = tmp_path / "real"
    real_root.mkdir()
    link_root = tmp_path / "link"
    link_root.symlink_to(real_root)
    job_dir = link_root / "job"
    (job_dir / "output").mkdir(parents=True)
    target = job_dir / "output" / "img_data_0.h5"
    target.write_bytes(b"ok")
    assert outputs._output_file(job_dir, "output/img_data_0.h5") == target


def test_provenance_rejects_dangling_symlink_and_incomplete_input_stage(tmp_path):
    bad_stage = tmp_path / "incomplete"
    bad_stage.mkdir()
    (bad_stage / "manifest.json").write_text(json.dumps({
        "stage": "test:stage", "complete": False, "outputs": [],
    }))
    with pytest.raises(ValueError):
        provenance.verify_input_stages([bad_stage / "manifest.json"])

    dest = tmp_path / "out_stage"
    with pytest.raises(ValueError, match="regular files, not symlinks"):
        with provenance.stage_directory(dest, "test:symlink", {"k": 1}, ()) as out:
            (out / "data.txt").write_text("ok")
            (out / "dangling").symlink_to(tmp_path / "nonexistent")


def test_source_closure_allows_relocated_transitive_inputs(tmp_path):
    stage = tmp_path / "remote_stage"
    stage.mkdir()
    (stage / "data.txt").write_text("ok")
    remote_ancestor = "/nonexistent-remote-host/upstream/input.dat"
    (stage / "manifest.json").write_text(json.dumps({
        "stage": "test:remote",
        "complete": True,
        "inputs": [remote_ancestor],
        "outputs": [{"path": "data.txt", "bytes": 2}],
    }))
    closure = set(provenance.source_closure([stage / "manifest.json"]))
    assert (stage / "manifest.json").resolve() in closure
    assert (stage / "data.txt").resolve() in closure
    assert Path(remote_ancestor) in closure
    with pytest.raises(FileNotFoundError):
        list(provenance.source_closure([tmp_path / "missing_direct_input"]))
