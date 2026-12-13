"""Download the "Garden Gnome" from Poly Haven (CC0) and turn it into a printable solid STL.

Model: https://polyhaven.com/a/garden_gnome  (by Bhargav Kubal, CC0)

usage: python examples/make_gnome.py [out.stl]      (run from the repository root; needs internet once)
"""
import os
import subprocess
import sys
import urllib.error
import urllib.request

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import supportgen as sg                      # noqa: E402
from prepare_model import prepare            # noqa: E402

BASE = 'https://dl.polyhaven.org/file/ph-assets/Models/gltf/1k/garden_gnome/'


def fetch(name, folder):
    path = os.path.join(folder, name)
    if not os.path.exists(path):
        try:
            req = urllib.request.Request(BASE + name, headers={'User-Agent': 'Mozilla/5.0'})
            with urllib.request.urlopen(req) as r:
                data = r.read()
            with open(path, 'wb') as f:
                f.write(data)
        except urllib.error.URLError:
            # Blender's bundled Python often has no certificate store; curl uses the system's
            subprocess.run(['curl', '-fsSL', '-A', 'Mozilla/5.0', '-o', path, BASE + name], check=True)
    return path


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, 'gnome.stl')
    folder = os.path.join(here, '_download', 'garden_gnome')
    os.makedirs(folder, exist_ok=True)
    gltf = fetch('garden_gnome_1k.gltf', folder)
    fetch('garden_gnome.bin', folder)
    V, F, up = prepare(gltf, height=80.0, lean=20.0, lift=4.0)
    sg.write_stl(out, V, F, b'Garden Gnome, Poly Haven, CC0')
    print('written', out)
    print('standing "up" in print coordinates (for --up): %.4f,%.4f,%.4f' % tuple(up))


if __name__ == '__main__':
    main()
