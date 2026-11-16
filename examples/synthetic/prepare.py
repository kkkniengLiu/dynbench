"""Download and verify the fixed public v1.1.0 software (standard library only)."""
import argparse
import hashlib
from pathlib import Path
import urllib.request
import zipfile

URL = 'https://github.com/kkkniengLiu/dynbench/releases/download/v1.1.0/DynBench_Code.zip'
SHA256 = '8b2af4fb19d3501da7a42c8689bc3992a4a8a09aa7e9a718b048515e2a559d58'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=Path('demo-software'))
    parser.add_argument('--archive', type=Path, help='Use an already downloaded ZIP, offline')
    args = parser.parse_args()
    if args.out.exists():
        parser.error('Output already exists; choose a fresh --out directory')
    data = args.archive.read_bytes() if args.archive else urllib.request.urlopen(URL, timeout=60).read()
    if hashlib.sha256(data).hexdigest() != SHA256:
        parser.error('Release SHA-256 mismatch; nothing extracted')
    import io
    with zipfile.ZipFile(io.BytesIO(data)) as archive:
        target = args.out.resolve()
        for item in archive.infolist():
            if not (target / item.filename).resolve().is_relative_to(target):
                parser.error('Unsafe archive member')
        archive.extractall(target)
    print('Verified v1.1.0 SHA-256:', SHA256)
    print('Software:', args.out / 'DynBench_Code')


if __name__ == '__main__':
    main()
