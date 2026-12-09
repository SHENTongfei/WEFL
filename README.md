# WEFL

开放共享仓库，用于集中存放和分享资料、代码与成果。

## 谁能做什么

| 身份 | 查看 / 下载 | 直接上传（push） | 贡献方式 |
| --- | --- | --- | --- |
| 任何人（无需登录） | 可以 | 不可以 | 见下方「如何贡献」 |
| 仓库协作者（需被邀请） | 可以 | 可以 | 直接 git push |

> GitHub 平台机制不允许匿名用户直接向仓库 push 文件，因此"任何人无需账号直接上传"在 GitHub 上无法实现。公开仓库的标准协作方式是 **Fork + Pull Request**；若希望某人能直接上传，请管理员把其 GitHub 用户名添加为协作者（Collaborator）。

## 如何贡献内容

### 方式一：Fork + Pull Request（推荐，任何人都能用）

1. 打开 https://github.com/SHENTongfei/WEFL ，点击右上角 **Fork**，把仓库复刻到自己的账号。
2. 在自己的 fork 中新建或修改文件，提交 commit。
3. 回到本仓库，点击 **New pull request**，选择你的 fork 分支，提交合并请求。
4. 管理员审核通过后合并，内容即进入本仓库。

### 方式二：成为协作者后直接上传

把你的 GitHub 用户名发给管理员，加入协作者后即可直接 push：

```bash
git clone https://github.com/SHENTongfei/WEFL.git
cd WEFL
# 放入文件后
git add .
git commit -m "add: 内容说明"
git push origin main
```

## 使用约定

- 按主题或项目在根目录建文件夹，文件名写清楚来源与日期。
- 单个文件上限 100 MB；更大的文件请使用 Git LFS 或外部网盘链接并附说明。
- 请勿上传密码、密钥、令牌等敏感信息。
