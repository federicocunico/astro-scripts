"""Has GitHub build the Windows programs from the published version, and downloads them to build/windows.

Needs the GitHub command line (gh), signed in with an account that can start the workflow.
"""
import json
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "build" / "windows"


def gh(*args, show=False):
    r = subprocess.run(["gh", *args], cwd=OUT.parents[1], text=True, stdout=None if show else subprocess.PIPE)
    if r.returncode:
        sys.exit("The Windows build did not work: see the messages above")
    return r.stdout


def runs():
    return [r["databaseId"] for r in json.loads(gh("run", "list", "--workflow", "build.yml", "--event", "workflow_dispatch", "--json", "databaseId"))]


def main():
    if not shutil.which("gh"):
        sys.exit("The GitHub command line is needed: https://cli.github.com")
    before = set(runs())
    gh("workflow", "run", "build.yml")
    for _ in range(30):
        time.sleep(2)
        new = [r for r in runs() if r not in before]
        if new:
            break
    else:
        sys.exit("GitHub did not start the build: look at the Actions page of the repository")
    print("GitHub is building the Windows programs, it takes a few minutes")
    gh("run", "watch", str(new[0]), "--exit-status", "--interval", "15", show=True)
    with tempfile.TemporaryDirectory() as tmp:
        gh("run", "download", str(new[0]), "--name", "windows", "--dir", tmp)
        OUT.mkdir(parents=True, exist_ok=True)
        for f in sorted(Path(tmp).iterdir()):
            shutil.copy2(f, OUT / f.name)
            print(f"build/windows/{f.name}  {f.stat().st_size / 1e6:.0f} MB")


if __name__ == "__main__":
    main()
