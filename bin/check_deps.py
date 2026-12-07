import importlib
import subprocess
import sys

REQUIRED = {
    "Bio": "biopython",
    "gffutils": "gffutils",
}

def is_installed(import_name: str) -> bool:
    try:
        importlib.import_module(import_name)
        return True
    except ImportError:
        return False

def pip_install(pip_name: str) -> bool:
    print(f"[INFO] Installing {pip_name} ...")
    try:
        subprocess.check_call(
            [sys.executable, "-m", "pip", "install", pip_name]
        )
        return True
    except subprocess.CalledProcessError as e:
        print(f"[ERROR] Failed to install {pip_name}: {e}", file=sys.stderr)
        return False

def main() -> int:
    missing = []
    for import_name, pip_name in REQUIRED.items():
        if is_installed(import_name):
            print(f"[OK] {import_name} ({pip_name}) is installed.")
        else:
            print(f"[MISSING] {import_name} ({pip_name}) is not installed.")
            missing.append((import_name, pip_name))

    if not missing:
        print("[DONE] All dependencies are satisfied.")
        return 0

    failed = []
    for import_name, pip_name in missing:
        if pip_install(pip_name):
            importlib.invalidate_caches()
            if is_installed(import_name):
                print(f"[OK] {import_name} ({pip_name}) installed successfully.")
            else:
                print(f"[WARN] {pip_name} installed but import still fails.")
                failed.append(pip_name)
        else:
            failed.append(pip_name)

    if failed:
        print(f"[ERROR] Could not install: {', '.join(failed)}", file=sys.stderr)
        return 1

    print("[DONE] All missing dependencies were installed.")
    return 0

if __name__ == "__main__":
    sys.exit(main())
