"""启动脚本：在隔离模式（python -I）下也能运行。用法：python -I agecheck_cli.py audit --tissue ... （参数同 python -m agecheck）"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from agecheck.cli import main
sys.exit(main())
