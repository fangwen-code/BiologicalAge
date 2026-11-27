"""演示模式常量。

占位 CpG 位点名：格式合法，但不是模型真实位点。
Demo 文件与合成演示模型共用这组名字，避免泄露真实特征集。
"""


def demo_cpg_names(n: int = 5) -> list[str]:
    return [f"chr{(i % 22) + 1}_{900000000 + i}" for i in range(n)]


DEMO_CPG_NAMES = demo_cpg_names(5)
