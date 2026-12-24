# 上传到 GitHub

只上传 code_release 这一层的代码和汇总输入。可以直接使用同目录外的 GitHub 上传包，包内已排除 outputs、旧稿、原始资料和内部研究记录。

## 用网页上传

1. 登录 GitHub，点右上角的加号，选择 **New repository**。仓库名可用 semaglutide-mash-china。投稿前先选 **Private**，由作者确认公开和许可安排后再调整可见性。
2. 解压 GitHub 上传包，把里面的文件和文件夹上传到仓库根目录。已有文件的仓库可以用 **Add file → Upload files**。空仓库可以选 **uploading an existing file**。确认根目录能直接看到 README.md、run.py、src 和 inputs。
3. 点 **Commit changes**。上传后检查代码目录、聚合输入和 .gitignore。后续修订可通过 Git 提交。
4. 正式投稿时，按选定期刊的要求决定仓库是否公开以及是否按某个标签或提交版本引用。代码许可由作者确认。

## 用 PowerShell 上传

安装 Git for Windows。先在 GitHub 建空仓库。使用下面命令时，打开解压目录中的 PowerShell，并把 YOUR-ACCOUNT 换成自己的账号。

```powershell
git init -b main
git add .gitignore README.md UPLOAD_GITHUB_zh.md requirements.txt run.py src inputs
git diff --cached --stat
git commit -m "Add v46 analysis and aggregate inputs"
git remote add origin https://github.com/YOUR-ACCOUNT/semaglutide-mash-china.git
git push -u origin main
```

若 Git 提示首次提交需要身份，按提示设置 git config user.name 和 git config user.email 后重试提交。推送时按 Git Credential Manager 的浏览器登录提示授权。

[GitHub 官方命令行上传说明](https://docs.github.com/en/migrations/importing-source-code/using-the-command-line-to-import-source-code/adding-locally-hosted-code-to-github)
