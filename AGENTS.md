# AGENTS.md

* For all your actions, consider the info given under docs/project_info/contributing.rst
* Use `pixi run -e dev` to execute tests, custom code or checks.
* Use `pixi run format` to format the code.
* Add tests to matching existing test modules if possible.
* For integration tests that need workflows, use the pattern with ``run(dpath(...))` and a dedicated test subfolder with Snakefile found in tests/tests.py.
* If new test modules are better, make sure to also add them to the respective pixi tasks.