"""Run the unit tests without pytest:  python run_tests.py   (pytest also works if installed)."""
import importlib.util
import os
import pathlib
import sys
import tempfile
import traceback

root = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, root)
spec = importlib.util.spec_from_file_location("test_lentibc", os.path.join(root, "tests", "test_lentibc.py"))
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)

failed = 0
for name in sorted(n for n in dir(mod) if n.startswith("test_")):
    fn = getattr(mod, name)
    try:
        if "tmp_path" in fn.__code__.co_varnames[: fn.__code__.co_argcount]:
            with tempfile.TemporaryDirectory() as d:
                fn(pathlib.Path(d))
        else:
            fn()
        print("PASS", name)
    except Exception:
        failed += 1
        print("FAIL", name)
        traceback.print_exc()
print(f"\n{'ALL PASSED' if not failed else str(failed) + ' FAILED'}")
sys.exit(1 if failed else 0)
