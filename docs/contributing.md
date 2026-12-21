# Contributing

Contributions are welcome, and they are greatly appreciated! Every
little bit helps, and credit will always be given.

You can contribute in many ways:

## Types of Contributions

### Report Bugs

Report bugs at <https://github.com/Kaushikreddym/climdata/issues>.

If you are reporting a bug, please include:

-   Your operating system name and version.
-   Any details about your local setup that might be helpful in troubleshooting.
-   Detailed steps to reproduce the bug.

### Fix Bugs

Look through the GitHub issues for bugs. Anything tagged with `bug` and
`help wanted` is open to whoever wants to implement it.

### Implement Features

Look through the GitHub issues for features. Anything tagged with
`enhancement` and `help wanted` is open to whoever wants to implement it.

### Write Documentation

climdata could always use more documentation,
whether as part of the official climdata docs,
in docstrings, or even on the web in blog posts, articles, and such.

### Submit Feedback

The best way to send feedback is to file an issue at
<https://github.com/Kaushikreddym/climdata/issues>.

If you are proposing a feature:

-   Explain in detail how it would work.
-   Keep the scope as narrow as possible, to make it easier to implement.
-   Remember that this is a volunteer-driven project, and that contributions are welcome :)

## Get Started!

Ready to contribute? Here's how to set up climdata for local development.

1.  Fork the climdata repo on GitHub.

2.  Clone your fork locally:

    ```shell
    $ git clone git@github.com:your_name_here/climdata.git
    ```

3.  Install your local copy into a virtualenv. Assuming you have
    virtualenvwrapper installed, this is how you set up your fork for
    local development:

    ```shell
    $ mkvirtualenv climdata
    $ cd climdata/
    $ pip install -e . -r requirements_dev.txt
    ```

4.  Create a branch for local development:

    ```shell
    $ git checkout -b name-of-your-bugfix-or-feature
    ```

    Now you can make your changes locally.

5.  When you're done making changes, check that they pass ruff and the
    tests:

    ```shell
    $ ruff check .
    $ pytest
    ```

    Both tools are in `requirements_dev.txt`. Tests in
    `tests/test_datasets_extraction.py` need network access or local data
    and may fail offline.

6.  Commit your changes and push your branch to GitHub:

    ```shell
    $ git add .
    $ git commit -m "Your detailed description of your changes."
    $ git push origin name-of-your-bugfix-or-feature
    ```

7.  Submit a pull request through the GitHub website.

## Pull Request Guidelines

Before you submit a pull request, check that it meets these guidelines:

1.  The pull request should include tests.
2.  If the pull request adds functionality, update the docs and the
    docstrings (Google style); the API reference is generated from them.
3.  The pull request should work for Python 3.10 and later.
4.  Docs must build with `mkdocs build --strict`.
5.  Example notebooks: one first cell of imports and constants, no saved
    outputs, no local paths, and cells that need credentials tagged
    `requires-credentials` and `nbval-skip`. Check with:

    ```bash
    ruff check docs/examples/*.ipynb docs/examples/*/*.ipynb
    python scripts/check_notebooks.py
    ```
