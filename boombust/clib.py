"""Compiles the two C files on first use (needs gcc or clang) and loads them."""
import ctypes, os, subprocess, tempfile
HERE = os.path.dirname(os.path.abspath(__file__))

def load(name, flags):
    src, lib = os.path.join(HERE, "csrc", name + ".c"), os.path.join(HERE, "csrc", "lib%s.so" % name)
    if not os.path.exists(lib) or os.path.getmtime(lib) < os.path.getmtime(src):
        fd, tmp = tempfile.mkstemp(suffix=".so", dir=os.path.dirname(lib)); os.close(fd)
        subprocess.check_call([os.environ.get("CC", "cc"), "-O3", "-march=native"] + flags + ["-fPIC", "-shared", "-o", tmp, src, "-lm"])
        os.replace(tmp, lib)                                  # atomic, so that parallel processes can start together
    return ctypes.CDLL(lib)
