#!/usr/bin/env python3
import os
import sys
import distutils

def main():
    # distutils 모듈 파일의 디렉토리 위치를 확인합니다.
    distutils_dir = os.path.dirname(distutils.__file__)
    dummy_path = os.path.join(distutils_dir, "msvccompiler.py")

    # 이미 파일이 존재하는 경우 안내 메시지를 출력합니다.
    if os.path.exists(dummy_path):
        print(f"'{dummy_path}' already exists. No changes made.")
        sys.exit(0)

    # dummy 모듈 내용을 작성합니다.
    dummy_content = (
        "# Dummy msvccompiler for Linux environments\n"
        "def get_build_version():\n"
        "    return '0'\n"
    )

    try:
        with open(dummy_path, "w") as f:
            f.write(dummy_content)
        print(f"Created dummy msvccompiler module at: {dummy_path}")
    except Exception as e:
        print(f"Error writing dummy module: {e}")
        sys.exit(1)

if __name__ == "__main__":
    main()
