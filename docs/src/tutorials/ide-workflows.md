# IDE Workflows for Julia

> [!TIP]
> Working in an editor with live REPL integration makes interactive Julia work much smoother. Choose whichever editor fits your workflow.

While the Julia REPL works on its own, most users pair it with an editor that adds syntax highlighting, inline docs, and a shortcut to send lines or selections directly to a running Julia REPL.

## VS Code / VSCodium

[Visual Studio Code](https://code.visualstudio.com/) is the most widely used editor for Julia.
[VSCodium](https://vscodium.com/) is an open-source build of VS Code without Microsoft telemetry that uses the same extensions.

Install the **[Julia extension](https://marketplace.visualstudio.com/items?itemName=julialang.language-julia)** (`julialang.language-julia`) for:

- Integrated REPL (send lines or selections with `Shift+Enter`)
- Inline evaluation results and variable display
- Debugger, profiler, and plot pane
- Workspace variable explorer and data viewer

Install it from the **Extensions panel** (`Ctrl+Shift+X`) by searching for `Julia`.

:::tip Windows users: shell mode fix
If Julia's shell mode (`;` in the REPL) does not work inside VS Code, installing [Git Bash](https://git-scm.com/install/) and adding the following to your VS Code `settings.json` (`Ctrl+Shift+P` → *Preferences: Open User Settings (JSON)*) has worked in practice:

```json
{
    "terminal.integrated.env.windows": {
        "SHELL": "C:\\Program Files\\Git\\bin\\bash.exe",
        "Path": "${env:Path};C:\\Program Files\\Git\\usr\\bin"
    },
    "terminal.integrated.profiles.windows": {
        "Git Bash": {
            "path": "C:\\Program Files\\Git\\bin\\bash.exe"
        }
    },
    "terminal.integrated.defaultProfile.windows": "Git Bash"
}
```

:::

## Positron

[Positron](https://positron.posit.co/) is an open-source fork of VS Code by Posit (makers of RStudio) built for R and Python, with built-in *Connections*, *Variables*, and *Plots* panes that feel familiar to RStudio users.

A **[positron-julia extension](https://open-vsx.org/extension/ntluong95/positron-julia)** is available on Open VSX via the Extensions panel, though it is still in early development and may be unstable.

## JetBrains IDEs

[JetBrains](https://www.jetbrains.com/) IDEs (IntelliJ IDEA, PyCharm, etc.) support Julia via the **[Flexible Julia plugin](https://plugins.jetbrains.com/plugin/29356-flexible-julia)**, providing:

- Language server support (completion, go-to-definition, refactoring)
- Integrated Julia REPL
- Package manager UI

> [!NOTE]
> JetBrains IDEs are commercial software, though free community editions and academic licenses are available.

## Neovim + Iron.nvim

For terminal workflows, [Neovim](https://neovim.io/) with **[Iron.nvim](https://github.com/Vigemus/iron.nvim)** provides a lightweight setup:

- `iron.nvim` opens a Julia REPL split and sends lines, visual selections, or files with configurable keymaps
- Pair with **[nvim-lspconfig](https://github.com/neovim/nvim-lspconfig)** and `julials` for completion and diagnostics
