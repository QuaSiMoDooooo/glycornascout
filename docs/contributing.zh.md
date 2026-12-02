# 贡献指南

参见仓库根目录的 `CONTRIBUTING.md`。

## 必需检查

```bash
pre-commit run --all-files
ruff check .
ruff format --check .
mypy src/
pytest
mkdocs build --strict
```

## 合同变更

在同一次变更中更新 package 代码、测试、文档和示例。原生合同变更还要更新对应的 Web/原生验收记录。
