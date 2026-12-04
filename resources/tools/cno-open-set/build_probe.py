"""Build a research probe against the existing Ninja Release build."""
import json
from pathlib import Path
import shlex
import subprocess
import sys

build, source, executable = (Path(arg).resolve() for arg in sys.argv[1:])
commands = json.loads((build / "compile_commands.json").read_text())
entry = next(row for row in commands if row["file"].endswith("/ElementClassifier.cpp"))
compile_args = shlex.split(entry["command"])
object_file = executable.with_suffix(".o")
compile_args[compile_args.index("-o") + 1] = str(object_file)
compile_args[compile_args.index("-c") + 1] = str(source)
executable.parent.mkdir(parents=True, exist_ok=True)
subprocess.run(compile_args, cwd=entry["directory"], check=True)
commands = subprocess.check_output(["ninja", "-t", "commands", "rhbm_gem_cli"], cwd=build, text=True)
link_args = shlex.split(commands.splitlines()[-1])
link_args = link_args[link_args.index("&&") + 1 : -2]
main_object = next(i for i, x in enumerate(link_args) if x.endswith("/main.cpp.o"))
link_args[main_object] = str(object_file)
link_args[link_args.index("-o") + 1] = str(executable)
subprocess.run(link_args, cwd=build, check=True)
