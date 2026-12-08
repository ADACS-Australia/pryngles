Guide to developers
===================

In this guide you will find common procedures for developers.

Run `make help` to list the common tasks (install, test, docs, release).

Installing locally pryngles
---------------------------

To install pryngles from the local directory:

```
python -m pip install -e .
```

To also install the development and docs dependencies, use `make install`
with an activated environment (or pass `PYTHON=/path/to/python`).  With uv,
use `make uv-install`, which creates or updates `.venv`.  Run `make help`
to list all the available tasks.


Dependencies
------------

Dependencies are declared in `pyproject.toml`: `dependencies` for the
package itself and the `dev` and `docs` groups under `[dependency-groups]`
for development.  With an activated environment (and pip 25.1 or newer)
they can be installed with `make install` or
`python -m pip install --group dev --group docs -e .`; with uv use
`make uv-install`.

`uv.lock` pins the exact versions used by uv and by CI.  pip does not use
it, so pip users get the newest versions allowed by `pyproject.toml`.

To change a dependency:

1. Edit `pyproject.toml`.

2. Update the lock file (this is the only step that needs uv):

   ```
   make uv-lock
   ```

3. Commit `pyproject.toml` and `uv.lock` together.

CI installs with `uv sync --locked`, which fails if `uv.lock` does not match
`pyproject.toml`.  The same check can be run locally with
`make uv-lock-check`.

`make uv-lock` keeps the versions already pinned.  `make uv-lock-upgrade`
moves everything to the newest versions allowed by `pyproject.toml`; run the
tests afterwards.  Different uv versions can produce slightly different lock
files, so unrelated changes in `uv.lock` diffs are usually harmless.

`pandas` is currently capped at `<3.1`.  From pandas 3.1,
`df.loc[:, (bodies, effect)]` in `System.compute_lightcurve` drops the
`effect` column level.  Remove the cap once that is fixed.


Contribute
----------

For the contributor:

- Fork. Create a fork of the repository.

- Clone. Clone the repository locally.

- Contribute. Change the files you need to change.

- Stash. Create a copy of the files you have changed.
  ```
  git stash
  ```

- Pull from upstream, the remote of the main repository (add it once with
  `git remote add upstream <url>`).
  ```
  git pull upstream <branch>
  ```

- Pop.
  ```
  git stash pop
  ```

- Commit and push.
  ```
  git commit -am "Message"
  git push
  ```

- Pull request.

For the main developer:

- Accept pull request.

- Stash.
  ```
  git stash
  ```

- Pull.
  ```
  git pull
  ```

- Pop.
  ```
  git stash pop
  ```

- Commit and push.
  ```
  git commit -am "Message"
  git push
  ```

Developing Cycle
----------------

Tasks:

- Change an existing module.
- Create a new module.
- Release a new version or a test version (see below).

### Change an existing module

1. Edit the module in `src/pryngles/<module>.py`.

2. Add or update the tests in `tests/test_<module>.py`.

3. Test the module:

   ```
   python -m pytest tests/test_<module>.py
   ```

4. Test the whole package, and run the regression tests (see
   `tests/regression/README.md`):

   ```
   make test
   make test-regression
   ```

   With uv, use `make uv-test` and `make uv-test-regression` instead.

5. If you changed docstrings or the README, build the docs.  Warnings are
   errors:

   ```
   make docs
   ```

   With uv, use `make uv-docs`.

### Create a new module

1. Create `src/pryngles/<module>.py`, import its public names in
   `src/pryngles/__init__.py` and add them to `__all__`.

2. Write the tests in `tests/test_<module>.py`.

3. Add a page for it in `docs/include/api/` and list it in the `toctree`
   of `docs/include/api/api.rst`.

4. Test the module and the whole package as described above.

Version management
------------------

- The version is defined in one place, `src/pryngles/version.py`.  `pyproject.toml` reads
  it from there, so there is nothing else to keep in sync.

- Releases are numbered `x.y.z`.  Test versions uploaded to TestPyPI add a
  fourth number, `x.y.z.w`: if we are in version 1.0.2 and want to release a
  test version it will be 1.0.2.1.


Each time a new version is released, either in the production or test
platform, the src/pryngles/version.py is updated.

The version variable is available as:

```
from pryngles import *
print(version)
```

or the preferred:

```
import pryngles as pr
print(pr.version)
```

Release a test version
----------------------

Test versions are uploaded to TestPyPI.  Set the version `x.y.z.w` in
`src/pryngles/version.py` (see *Version management* above), commit the
change and then:

```
make release-test
```

or, with uv:

```
make uv-release-test
```

Both refuse to run if tracked files have uncommitted changes.  They remove
any old `dist/` and `build/`, build the sdist and wheel into `dist/` and
upload them to TestPyPI.  `make build` only builds them and runs `twine
check`; `make uv-build` only builds them with uv.

`make release-test` uses `python -m build` and `twine`, which have to be
installed (`python -m pip install build twine`); twine asks for credentials
(use an API token, user name `__token__`) or reads `~/.pypirc`.
`make uv-release-test` uses `uv build` and `uv publish`; set
`UV_PUBLISH_TOKEN` to a TestPyPI API token first.  The version currently in
the source can be obtained with:

```
python -c "from pryngles.version import version; print(version)"
```

Then check it in a clean virtual environment (see below).  The extra index
provides the dependencies, which are not on TestPyPI:

```
python -m pip install --index-url https://test.pypi.org/simple/ --extra-index-url https://pypi.org/simple pryngles==x.y.z.w
python -c "import pryngles as pr; print(pr.version)"
```

and execute the notebooks `examples/pryngles-test-releases.ipynb` and
`tutorials/Quickstart-System.ipynb` (run the latter from inside `tutorials/`,
it saves its figures to `../gallery`).

Release a new version
---------------------

To release a new version of the package to the PyPI repo, set the new version
`x.y.z` in `src/pryngles/version.py`, commit the change and then:

```
make release
```

or, with uv:

```
make uv-release
```

They work like `make release-test` and `make uv-release-test` (same checks
and tools, see above), but upload to PyPI, so use a PyPI API token.

Then tag the released commit and push the tag, where `<remote>` is the remote of
the main repository.  Both release targets refuse to run with uncommitted
changes, so `HEAD` is the commit that was built:

```
git tag -a vx.y.z -m "Version x.y.z"
git push <remote> vx.y.z
```

The tag is what ties a release on PyPI to the code it was built from, and a
GitHub release can be created from it.

Then check the release in a clean virtual environment (see below):

```
python -m pip install -U pryngles
python -c "import pryngles as pr; print(pr.version)"
```

and execute the notebooks `examples/pryngles-test-releases.ipynb` and
`tutorials/Quickstart-System.ipynb` (run the latter from inside `tutorials/`).

Create a virtual environment to test Pryngles
---------------------------------------------

To check that a released version installs and works, use a clean virtual
environment outside the repository:

```
python3 -m venv /tmp/pryngles-test
source /tmp/pryngles-test/bin/activate
```

With uv use `uv venv /tmp/pryngles-test` instead.  uv environments have no
pip, so replace `python -m pip install` by `uv pip install` in the commands
below.

To execute the notebooks install Jupyter in the environment and start it from
there, so that it uses that Python:

```
python -m pip install jupyter
jupyter-notebook
```

If you start Jupyter from another environment, register this one as a kernel
and select it in the notebook:

```
python -m ipykernel install --user --name pryngles-test
```

To leave the environment use `deactivate`, and to remove it delete its
directory:

```
deactivate
rm -rf /tmp/pryngles-test
```

Create a branch 
---------------

If you want to create a branch `newbranch` use:

```
git checkout -b newbranch
```

Change to another branch:

```
git checkout master
```

Pryngles Data Repository
------------------------

The newest versions of Pryngles depend on different sources of data.

Data is stored in a Google Drive repository.

These are the routines in Google Script to create a list of files:

function generate_index_file() {
  /*
  Based in: https://stackoverflow.com/questions/72952526/convert-entire-google-sheet-to-xlsx-file
  */
  var index_file_id='10dESUJnwt4WSkGn-LaLeVM_xOmVwxrYb';

  try {
    var ss = SpreadsheetApp.getActive();
    var url = 'https://docs.google.com/feeds/download/spreadsheets/Export?key=' + ss.getId() + '&exportFormat=xlsx';
    //Folder: https://drive.google.com/drive/folders/1iZ0lpNQmzPE71j7ZcIgnZvFXwTJnVGoj?usp=drive_link
    var folder = DriveApp.getFolderById('1iZ0lpNQmzPE71j7ZcIgnZvFXwTJnVGoj'); 

    var params = {
      method: 'get',
      headers: { Authorization: 'Bearer ' + ScriptApp.getOAuthToken() },
      muteHttpExceptions: true,
    };

    var blob = UrlFetchApp.fetch(url, params).getBlob();

    blob.setName(ss.getName() + '.xlsx');
    DriveApp.getFileById(index_file_id).update(blob);

  } catch (f) {
    Logger.log(f.toString());
  }
}

function list_files() {
    var sheet = SpreadsheetApp.getActive().getSheetByName('index');
    sheet.clear();
    var row = ["fullpath","filename","fileid","filesize_Mb","driveurl","downurl"];
    sheet.appendRow(row);

    var folder = DriveApp.getFolderById("1iZ0lpNQmzPE71j7ZcIgnZvFXwTJnVGoj") 
    var nfiles = processFolder(folder,".",2);
    
    function processFolder(folder,parent,contador) {
      var i = contador;
      var files = folder.getFiles();
      while (files.hasNext()) {
        var file = files.next();
        var row = [
          parent+"/"+file.getName(),
          file.getName(),
          file.getId(),
          file.getSize()/1e6,
          '="https://drive.google.com/file/d/"&$C'+i+'&"/view?usp=drive_link"',
          '="https://docs.google.com/uc?export=download&id="&$C'+i,
          ];
        Logger.log(row);
        sheet.appendRow(row);
        i++;
      }
      nfiles = i;
      var folders = folder.getFolders();
      while (folders.hasNext()){
        folder = folders.next();
        nfiles = processFolder(folder,parent+"/"+folder.getName(),nfiles);
      }
      return nfiles;
    }
}

<!-- TODO: this section describes the existing cpixx C extension; delete it when cpixx is replaced by numba. -->

C Extension
-----------

A great presentation about C types:
https://indico.ictp.it/event/7657/session/4/contribution/19/material/1/0.pdf.

Ctypes and arrays:
https://stackoverflow.com/questions/62940186/how-can-i-create-and-pass-as-argument-a-multidimensional-ctypes-array

Ctypes and multidimensional array:
https://github.com/dvida/py-ctypes-multidimensional-arrays

Here it is a description on how to add an extension to the package.

1. Prepare a file with the routine, eg. `src/pryngles/cpixx/cpixx.c`

   ```C
   double spline(double x[],double y[],int n,double y2[])
   {
      int i,k;
      double u[1000];
      double sig,p,qn,un;
   
      y2[0] = 0;
      u[0] =  0;
      
      for(i=1;i<n-1;i++){
	sig= (x[i]-x[i-1])/(x[i+1]-x[i-1]);
	p= sig*y2[i-1]+2;
	y2[i]= (sig-1)/p;
	u[i]= (6*((y[i+1]-y[i])/(x[i+1]-x[i]) - (y[i]-y[i-1])/
		  (x[i]-x[i-1]))/(x[i+1]-x[i-1]) - sig*u[i-1])/p;
      }
      
      qn= 0;
      un= 0;
      y2[n-1]= (un-qn*u[n-2])/(qn*y2[n-2]+1);
      
      for(k=n-2;k>=0;k--){
	y2[k]= y2[k]*y2[k+1]+u[k];
      }
      
      double sum=0.0;
      for(i=0;i<n;i++){
	sum+=y2[i];
	printf("%lf\n",y2[i]);
      }
      
      printf("%lf\n",sum);
      return sum;
   }      
   ```

2. Add the extension to `[tool.setuptools]` in `pyproject.toml`:

   ```toml
   ext-modules = [
       {name = "pryngles.cpixx", sources = ["src/pryngles/cpixx/cpixx.c"] }
   ]
   ```

3. Install:

   ```
   pip install -e .
   ```

4. Import from python:

   ```python
   import ctypes
   import numpy as np
   import glob
   from pryngles.misc import get_data
   
   libfile = glob.glob(get_data('../cpixx*.so'))[0]
   cpixx=ctypes.CDLL(libfile)
   
   n=10
   x=np.arange(1.0,n+1,1.0)
   y=x**2
   y2=np.zeros_like(y)
   
   cpixx.spline.restype = ctypes.c_double
   cpixx.spline.argtypes = [
       np.ctypeslib.ndpointer(dtype=float),
       np.ctypeslib.ndpointer(dtype=float),
       ctypes.c_int,
       np.ctypeslib.ndpointer(dtype=float),
   ]
   suma=cpixx.spline(x,y,n,y2)
   print(y2.sum(),suma)
   ```

Ctypes
------

Ctypes and Jupyter: https://stackoverflow.com/questions/62849806/using-ctypes-in-jupyter-notebook

To capture standard output from C extensions in Jupyter use wurlitzer:

```
pip install wurlitzer
```

In the notebook:

```
%load_ext wurlitzer
```

And done!

In order to call C routines in python use ctypes: https://coderslegacy.com/python/ctypes-tutorial/

Read:
- https://nesi.github.io/perf-training/python-scatter/ctypes
- https://stackoverflow.com/questions/8067171/ctypes-vs-c-extension

Useful documentation:
- https://docs.python.org/3/library/ctypes.html#module-ctypes

The alternative is to use Python:

- https://www.tutorialspoint.com/python/python_further_extensions.htm
- https://book.pythontips.com/en/latest/python_c_extension.html
- https://realpython.com/build-python-c-extension-module/
- https://docs.python.org/3/extending/extending.html

References
----------

- GitHub: https://git-scm.com/book/en/v2

- Readthedocs: https://docs.readthedocs.io/en/stable/tutorial/
