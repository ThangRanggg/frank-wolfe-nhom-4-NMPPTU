"""Chạy và lưu notebook bằng chính môi trường Python đang gọi script này."""
from pathlib import Path
import argparse
import os
import sys

import nbformat
from nbclient import NotebookClient
from jupyter_client import KernelManager


def main():
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('notebooks', nargs='*', help='Đường dẫn tính từ gốc repo.')
    args = parser.parse_args()
    paths = args.notebooks or ['vi-du-4-1/vi-du-4-1.ipynb', 'vi-du-4-2/vi-du-4-2.ipynb']
    for name in paths:
        path = root / name
        notebook = nbformat.read(path, as_version=4)
        manager = KernelManager(kernel_name='python3')
        # Tránh dùng nhầm Python của kernelspec khác với môi trường đã cài requirements.
        manager.kernel_spec.argv[0] = sys.executable
        client = NotebookClient(notebook, km=manager, timeout=180,
                                resources={'metadata': {'path': str(path.parent)}})
        print(f'Đang chạy {name} ...', flush=True)
        client.execute(cleanup_kc=True,
                       env={**os.environ, 'MPLBACKEND': 'module://matplotlib_inline.backend_inline'})
        nbformat.write(notebook, path)
        print(f'Đã chạy và lưu {name}', flush=True)


if __name__ == '__main__':
    if hasattr(sys.stdout, 'reconfigure'):
        sys.stdout.reconfigure(encoding='utf-8')
    main()
