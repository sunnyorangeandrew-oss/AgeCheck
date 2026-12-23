"""AgeCheck（衰老信号体检）：检查人体组织衰老转录组分析中由死亡方式等造成的偏差，
并列给出校正前后两版结果、活人基准裁判、推荐做法与白话报告。"""
__version__ = '0.1.0'
from . import core, data, benchmarks, recommend, report  # noqa: F401
