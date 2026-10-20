# Publishing to PyPI

`.github/workflows/publish-pypi.yml` builds the sdist and the wheels for all
three platforms, then publishes them. It runs in two ways:

- **Manually** (Actions tab -> "Publish to PyPI" -> Run workflow, or
  `gh workflow run publish-pypi.yml`). You choose the target: `testpypi`
  or `pypi`.
- **Automatically when a GitHub Release is published.** This always
  publishes to real PyPI.

Publishing uses [Trusted Publishing](https://docs.pypi.org/trusted-publishers/)
(OIDC), so no API token is stored in the repo. Trusted Publishing needs a
one-time setup that you do while logged in to your own PyPI accounts.

## One-time setup

1. **Create accounts** at [pypi.org](https://pypi.org/account/register/)
   and [test.pypi.org](https://test.pypi.org/account/register/). They are
   separate sites, each with its own login.

2. **Add a pending trusted publisher on both sites.** Go to your account ->
   Publishing -> "Add a new pending publisher". This works before the
   `physicellpy` project exists on PyPI. Enter:
   - Project name: `physicellpy`
   - Owner: `rheiland`
   - Repository: `physicellpy`
   - Workflow filename: `publish-pypi.yml`
   - Environment name: `pypi` on pypi.org, `testpypi` on test.pypi.org

   The environment names must match the ones the workflow's `publish` job
   uses.

3. **Create two GitHub environments** in this repo's Settings ->
   Environments, named exactly `pypi` and `testpypi`. Consider adding a
   required-reviewer rule to `pypi`. A real release then needs a manual
   approval, even when it's started automatically by a GitHub Release.

## Test on TestPyPI first

Run the workflow manually with target `testpypi`, then check that the
package installs:

```bash
pip install -i https://test.pypi.org/simple/ --extra-index-url https://pypi.org/simple/ physicellpy
```

`--extra-index-url` is there so `numpy` can be installed from real PyPI.

Only after that works should you run with target `pypi` or publish a GitHub
Release.

Note: `publish-pypi.yml` has not been run end-to-end yet. The TestPyPI run
is where you'll find any problems.
