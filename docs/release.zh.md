# 发布流程

## 版本策略

package 使用 PEP 440 和 Semantic Versioning：

- major：Python API 或 YAML 合同不兼容；
- minor：新增流程、工具或向后兼容选项；
- patch：不改变公开合同的修复。

## 发布前检查

```bash
python scripts/check-release-metadata.py
ruff check .
ruff format --check .
mypy src/
pytest
mkdocs build --strict
python -m build
twine check dist/*
python scripts/verify-release-artifacts.py --dist dist
```

更新 `pyproject.toml` 版本，然后更新 `CHANGELOG.md`、`CITATION.cff` 和 `recipes/meta.yaml`。

发布 workflow 在安装构建依赖前运行 `check-release-metadata.py`。示例仓库值、占位作者地址、Conda 来源 checksum 或缺失元数据仍存在时，tag 会在发布前失败。

## Tag

```bash
git tag -a v0.1.0 -m "Release v0.1.0"
git push origin v0.1.0
```

候选版本保持 `0.1.0`，不增加预发行或补丁后缀。发布工作流只接受 `v0.1.0`，同时
核对 wheel 文件名 `glycornascout-0.1.0-py3-none-manylinux_2_39_x86_64.whl`、
sdist `glycornascout-0.1.0.tar.gz`、两份元数据和源码提交。

复用 wheel 门禁在 Python 3.11、3.12、3.13 下执行；最后的封存任务上传
`verified-dist` 和包含两个 SHA-256 的 JSON 回执。PyPI 任务只下载这些工件、重算
哈希，然后调用 Trusted Publishing，不会再次构建发行物。

## PyPI Trusted Publishing

配置：

- PyPI project：`glycornascout`；
- workflow：`publish.yml`；
- GitHub environment：`release`；
- permissions：OIDC `id-token: write`。

仓库不保存 PyPI API token。

## 文档版本

```bash
mike deploy --push --alias-type copy 0.1.0
python scripts/sync-latest-doc-alias.py --repair
mike set-default --push latest
```

文档 workflow 从主分支部署 `dev`。`v0.1.0` 等 tag 只有在共享 wheel 门禁通过后
才部署 `0.1.0`。随后别名修复把 `latest` 指向最新正式语义版本，防止旧 tag 把
别名回滚。Material 通过配置的 `mike` provider 读取当前版本。

同一套受门禁保护的正式文档也可以在不创建或移动 tag 的情况下重建：推送路径与
package 版本完全一致的 `release/0.1.0` 分支即可。workflow 会拒绝版本与分支路径
不一致的请求，先执行共享 wheel 门禁，之后才更新 `0.1.0`、修复 `latest` 并部署
正式 Pages artifact。这样文档修复不必提前触发 PyPI tag。

Mike 的 `gh-pages` 分支是持久版本存储。工作流使用
`scripts/export-pages-site.py` 导出该分支，再通过
`actions/upload-pages-artifact` 与 `actions/deploy-pages` 正式部署。文档部署不
依赖 PyPI 上传。构建、合同检查或工件校验失败时会在 Pages 部署前停止，当前线上
站点保持不变。

上传正式 Pages artifact 前，部署任务会删除同一 workflow run 早先尝试遗留的
`github-pages` artifact。由此重跑保持幂等，`actions/deploy-pages` 每次只会看到
一个同名 artifact，不会因重复上传而失败。

共享门禁封存的 wheel 与 sdist 只有在再次核对回执、源码提交、大小和 SHA-256 后，
才会同时写入 `gh-pages` 的版本级兼容路径 `assets/dist/0.1.0/` 和不可变路径
`assets/dist/0.1.0/<source-commit>/`。同一批字节与回执随后进入正式 Pages
artifact。导出完成后，`dev`、`0.1.0` 与 `latest` 中的安装命令统一改写为源码提交级
路径；后续部署重新导出持久分支时也会重复该改写。因此公开安装命令能够明确指向
同一源码修订与同一组工件字节，直到后续 PyPI 发布成功。

每个 Mike 版本同时包含根路径英文文档和 `/zh/` 中文文档。发布验收检查 `dev`、`0.1.0` 和 `latest` 中的语言切换、双语搜索和中文页面路由。

## 版本化文档门禁

发布前运行自包含的版本化站点检查：

```bash
python scripts/verify-versioned-docs.py
```

该检查把文档输入复制到临时 Git 仓库，构建 `0.1.0` 和指向它的 `latest` copy
alias，将 `latest` 设为默认版本，并断言两个版本路径都包含英文和中文页面。检查不会
向远端推送。同一检查在 CI 的 wheel 验证之前和文档部署 workflow 的 tag 发布之前
运行。

`dev`、`0.1.0` 和 `latest` 作为同一 GitHub Pages artifact 下的独立 Mike 版本
保留。语言切换和 canonical 链接必须留在所选版本内；公开验收同时覆盖三个通道的
中英文页面。

## Bioconda

1. 将已审核的 source distribution 发布到 PyPI。
2. 确认 PyPI sdist 可从规范 URL 下载，并与 `recipes/meta.yaml` 记录的 SHA-256 一致：

   ```bash
   curl -L --fail \
     https://files.pythonhosted.org/packages/source/g/glycornascout/glycornascout-0.1.0.tar.gz \
     -o /tmp/glycornascout-0.1.0.tar.gz
   sha256sum /tmp/glycornascout-0.1.0.tar.gz
   ```

   准备后续版本时使用 `scripts/update-conda-recipe.py`。它从已构建 sdist 计算 checksum，并只更新 recipe 来源块。Python sdist 排除 `recipes/`，因此绑定 checksum 不会修改被描述的归档。
3. 在干净 Bioconda 环境中测试 recipe。
4. 向 `bioconda-recipes` 提交 recipe。

## 容器

```bash
docker build -t ghcr.io/example/glycornascout:0.1.0 .
```

发布容器镜像需要目标 registry 和仓库权限。
