# Contributing 

### Code style

* Try to follow the [PEP 8](https://www.python.org/dev/peps/pep-0008/) style guide. A useful tool for automated formatting and linting is [ruff](https://docs.astral.sh/ruff/). We do allow lines upto 120 characters.
* Document functions using the [Google docstring](https://www.sphinx-doc.org/en/master/usage/extensions/example_google.html) convention
* Add unit tests to the `tests` directory. The tests are run with [pytest](https://docs.pytest.org/)

### Submitting code

If you would like to contribute, please submit a pull request. (See the [Github Hello World](https://guides.github.com/activities/hello-world/) example, if you are new to Github).

By contributing to the repository you state you own the copyright to those contributions and agree to include your contributions as part of this project under the BSD license.

### Bugs reports and feature requests

To submit a bug report or feature request use the [Github issue tracker](https://github.com/eendebakpt/oapackage/issues).
Search for existing and closed issues first. If your problem or idea is not yet addressed, please open a new issue.

### Testing

Continuous integration runs on [GitHub Actions](https://github.com/eendebakpt/oapackage/actions): the C++ library is built with CMake, the Python package is tested on Linux, and wheels for Linux, macOS and Windows are built with [cibuildwheel](https://cibuildwheel.pypa.io/). Pushing a tag of the form `v2.7.21` builds the wheels and uploads them to PyPI.

To perform tests run [`pytest`](https://docs.pytest.org/en/latest/). To obtain a [coverage](https://coverage.readthedocs.io) report, run
```
$ coverage run --source='./oapackage' -m pytest
$ coverage report --omit oapackage/markup.py,oapackage/_scanf.py
```

### Contact

For further information please contact Pieter Eendebak, pieter.eendebak at tno.nl

