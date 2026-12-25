"""Independent mocked guard tests; no scheduler or live processes touched."""
import importlib.util
import json
from pathlib import Path
import tempfile
from unittest.mock import Mock, patch
import hashlib

HERE = Path(__file__).resolve().parent
DRIVER = HERE.parent/"benchmark/run_benchmark.py"
spec = importlib.util.spec_from_file_location("benchmark_driver", DRIVER)
driver = importlib.util.module_from_spec(spec)
spec.loader.exec_module(driver)


def main():
    tests=[]
    process=Mock(pid=12345)
    process.poll.return_value=0  # Leader already exited; descendants remain.
    process.wait.return_value=0
    with patch.object(driver.os,"killpg",create=True) as kill, patch.object(driver.signal,"SIGKILL",9,create=True), patch.object(driver.time,"monotonic",side_effect=[0,1,16]), patch.object(driver.time,"sleep"):
        driver.stop_group(process)
        sent=[call.args[1] for call in kill.call_args_list]
        assert sent==[driver.signal.SIGTERM,0,driver.signal.SIGKILL],sent
        process.wait.assert_called_once_with(timeout=15)
    tests.append(dict(name="dead_leader_live_descendants_receive_KILL",status="pass"))
    with tempfile.TemporaryDirectory(dir=HERE) as root:
        q=Path(root)
        (q/"cpu.stat").write_text("usage_usec 123\n")
        for absent in ("memory_current","cpu_usage"):
            if absent=="memory_current":
                (q/"memory.current").write_text("invalid")
            else:
                (q/"memory.current").write_text("456")
                (q/"cpu.stat").write_text("nr_periods 12\n")
            try:
                driver.cgroup_usage(dict(version=2,unified=str(q)))
            except RuntimeError:
                tests.append(dict(name="missing_"+absent+"_refused",status="pass"))
            else:
                raise AssertionError("Missing accounting silently accepted")
        (q/"cpu.stat").write_text("usage_usec 123\n")
        result=driver.cgroup_usage(dict(version=2,unified=str(q)))
        assert result["usage_usec"]==123 and result["memory_current"]==456
    tests.append(dict(name="available_cgroup_counters_preserved",status="pass"))
    record=dict(status="mocked_guard_tests_pass",live_Linux_integration_test=False,tests=tests,
                driver_sha256=hashlib.sha256(DRIVER.read_bytes()).hexdigest(),test_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    with (HERE/"benchmark_guard_review_tests.json").open("x") as stream:json.dump(record,stream,indent=2)
    print(json.dumps(record,indent=2))


if __name__=="__main__":main()
