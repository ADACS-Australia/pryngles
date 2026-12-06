Guide to developers
===================

In this guide you will find common procedures for developers.

NOTE:
- You will need /bin/bash installed for Makefile properly works.

Pryngles Data Repository
------------------------

The newest versions of Pryngles depend on different sources of data.

Data is stored in a Google Drive repository.

This are the routines in Google Script for create a list of files:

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

2. Add the extension to the `setup.py`:

   ```python
    ext_modules=[
        setuptools.Extension(name="pryngles.cpixx",
                  sources=["src/pryngles/cpixx/cpixx.c",
                           ]),
    ],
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
   from pryngles import *
   
   libfile = glob.glob(Misc.get_data('../cpixx*.so'))[0]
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

Fortran tutorials:
- https://www.tutorialspoint.com/fortran/fortran_strings.htm
- https://www.famaf.unc.edu.ar/~vmarconi/numerico1/FortranTutorial.pdf

Run pixx on mac:
---------------

- Install intel homebrew:

  ```
  mkdir homebrew
  curl -L https://github.com/Homebrew/brew/tarball/master | tar xz --strip 1 -C homebrew
  mv homebrew /usr/local
  ```

- Add `/usr/local/bin` to $PATH in `.bashrc`.

- Create an alias:

  ```
  alias axbrew='arch -x86_64 /usr/local/homebrew/bin/brew'
  ```

- Uninstall llvm from the current homebrew:

  ```
  brew uninstall llvm
  ```

- Install llvm from the current homebrew:

  ```
  axbrew uninstall llvm
  ```

- Check architecture:

  ```
  lipo -info src/pryngles/pixx.cpython-39-darwin.so
  ```


Contribute
----------

For the contributor:

- Fork. Creata fork of the repository.

- Clone. Clone the repository locally.

- Contribute. Change the files you need to change.

- Stash. Create a copy of the files you have changed.
  ```
  git stash
  ```

- Pull from master.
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
  ```

Convert 
-------

Convert is the task in which the Jupyter notebooks are converted into python
files.  Conversion is required for releasing the packages.

There are two types of conversion:

- **Simple conversion**: Developing Jupyter notebooks are first
  converted into Python files and then parsed to extract testing
  codes.

  In simple conversion testing code starts with "if IN_JUPYTER:"
  conditional.  All code after a cell including the "--End--" string
  is ignored in simple conversion.

- **Advanced conversion**: Also called `xconvert`.  See *JupDev*
  section below. In the first stage of this procedure a simple
  conversion is performed.  Then the resulting python module files are
  parsed searching comments of the form "#@command" instructing the
  script to separate componentes by classes and constants.

  All classes in a file are first located in a `<module>-<class>.temp`
  file.

  All stand-alone methods, which are tagged with a `#@method <class>`
  command, are then appended to the `<module>-<class>.temp` file.

  Class documentation is also identified (variables `<class>_doc`) and
  placed in a proper plass in the class file.

  Once all the classes and methods are gathered the final python
  modules are assambled.

  All comments starting with `# #` and the blank lines surrounding
  them, which are titles in the Jupyter files are deleted.  As a
  result, only the internal comments are preserved.

  Constants of the modules are all gathered in the `consts.py` module.

  In all cases the `#@end:<section>` comment are used to delimitate block of
  code.

JupDev
------

`JupDev` is a programming style designed by Jorge I. Zuluaga and based
on Jupyter. It uses notebooks to write down and test the modules of a
package and python and bash scripts to generate programatically the
production source codes.

The module files in this style are called `dev/pryngles-module.ipynb`.
They have all the structure of Jupyter notebooks, they could have
titles and text.

Special comments helps to identify which code will be included in the
final version of the production files:

- `#@external`: show the beginning of the external packages required
  for the specific modules.  All the packages will be compiled in a
  file __packages.temp.

- `#@end:<section>`: marks the end of a code selection.

  NOTE: The end of a module is marked by `#@end:module`.

- `#@consts:<Module>`: show the beginning of constants associated to a
  module __packages.temp.

- `#@method:<Class>`: marks the begining of a method for a given
  class.

- `#@standalone`: marks the begining of standalone code in a module.
  The standalone code is always at the end of the final realease code.

- `#@data`: marks the beginning of data.

- `#@doc:<Class>`: marks the beginning of the class doc.

- `Class`: marks the beginning of a class of the package.  A file with
  the name `__<module>_<Class>.temp` is used to compile the methods
  used afterwards.

Temporal files:

- `__<module>_<Class>.temp`: temporal file with a Class and all the
  methods of a module.

- `__consts.temp`: temporal file containing all constants in the
  package (uppercase variables)

- `__<module>.temp`: file with the standalone code.

Once the `.temp` files are generated the production source code is
obtained by merging the corresponding files in the
`src/pryngles/<module>.py` and the
`src/pryngles/tests/test-<module>.py` directories.

Error types
-----------

See https://www.tutorialsteacher.com/python/error-types-in-python

Developing Cycle
----------------

Tasks:

- Change an existing module.
- Create a new module.
- Release and test a test version.
- Release and test a production version.

### Create a new module

1. Create a module from template:

   ```
   cp dev/template.ipynb dev/pryngles-module.ipynb
   ```

2. Open module notebook in Jupyter.

3. Develop module class and methods.

4. Write module class tests:

   ```python
   if IN_JUPYTER:
       def test_fun(self):
            """
      	    self.assertEqual(self.P.Nr,8,True)
            self.assertEqual(np.isclose([P.physics.wrot],
                                    [2*np.pi/PlanetDefaults.physics["prot"]],
                                    rtol=1e-7),
                         [True]*1)
            self.assertRaises(AssertionError,lambda:Observer(primary="Nada"))
	    """

	class Test(unittest.TestCase):pass
        Test.test_fun=test_fun
	unittest.main(argv=['first-arg-is-ignored'],exit=False)
   ```

5. Convert module notebooks to source code:

   ```
   make convert
   ```

6. Test the module:

   ```
   make test MOD=<module>
   ```

7. Test the whole package:
   
   ```
   make test
   ```

### Change an existing module

1. Change the corresponding module notebook `dev/pryngles-<module>.ipynb`.

2. Convert module notebooks to source code:

   ```
   make convert
   ```

3. Test the module:

   ```
   make test MOD=<module>
   ```

4. Test the whole package:
   
   ```
   make test
   ```

### Release and test a test version

1. Check the current version:

   - `python3 -c "from pryngles.version import version; print(version)"`

2. Set the version `x.y.z.w` in `src/pryngles/version.py`, commit it, then build and upload to TestPyPI:

   ```
   make release-test
   ```
   user: seap-udea, pass: Fmunu;mu=0
 
   For version numbers see below.

3. Change to the test virtual environment:

   ```
   workon pryngles-lab
   ```

4. Install all new dependencies. Example:

   ```
   python -m pip install anytree celluloid
   ```

5. Update the local version:

   ```
   pip install --index-url https://test.pypi.org/simple/ --extra-index-url https://pypi.org/simple pryngles==x.y.z.w
   ```
   
6. Open `Jupyter`:

   ```
   jupyter-notebook
   ```

7. Execute all notebooks:
   - `examples/pryngles-tutorial-quickstart.ipynb`
   - `papers/bright-side/pryngles-paper-figures.ipynb`

### Release and test a production version

1. Check the current version:

   - `python3 -c "from pryngles.version import version; print(version)"`

2. Set the version `x.y.z` in `src/pryngles/version.py`, commit it, then build and upload to PyPI:

   ```
   make release
   ```
   user: jorge.zuluaga, pass: Fmunu;mu=0

   For version numbers see below.

   Then tag the released commit and push the tag (`make release` refuses to run
   with uncommitted changes, so `HEAD` is the commit that was built):

   ```
   git tag -a vx.y.z -m "Version x.y.z"
   git push <remote> vx.y.z
   ```

3. Change to the test virtual environment:

   ```
   workon pryngles-stable
   ```

4. Update the local version:

   ```
   python -m pip install -U pryngles
   ```

5. Open `Jupyter`:

   ```
   jupyter-notebook
   ```

6. Execute all notebooks:
   - `examples/pryngles-tutorial-quickstart.ipynb`
   - `papers/bright-side/pryngles-paper-figures.ipynb`


7. Update public repository:

   ```
   make public
   ```

Version management
------------------

- The version is defined in one place, `src/pryngles/version.py`.  `pyproject.toml` reads
  it from there, so there is nothing else to keep in sync.

- Version 0: first release and design.  Example: 0.2.1

- Version 1: this will be the release when modularity of the package
  be improved.

- Version advance according to major changes.  Version 0.2.x are a
  family of the main version 0.2.

- All test versions have number.  Thus for instance: if we are in
  version 0.2.1, and want to release a test version it will be 0.2.1.1

- New version number scheme: 0.x.y (x-major, y-minor release), 0.x.y.z
  (z test version).


Each time a new version is released, either in the production or test
platform, the src/pryngles/version.py is updated.

Version variable can be upload as:

```
from pryngles import *
print(version)
```

or the preferred:

```
import pryngles as pr
print(pr.version)
```

Installing locally pryngles
---------------------------

To install pryngles from the local directory:

```
python -m pip install -e .
```

To also install the development and docs dependencies into the detected
environment (an active conda/venv, otherwise `uv sync` if uv is available,
otherwise a new `.venv`) use `make install`.  Run `make help` to list all
the available tasks.


Dependencies
------------

Dependencies are declared in `pyproject.toml`: `dependencies` for the
package itself and the `dev` and `docs` groups under `[dependency-groups]`
for development.  They can be installed with `make install` or, with
pip 25.1 or newer, `python -m pip install --group dev --group docs -e .`.

`uv.lock` pins the exact versions used by uv and by CI.  pip does not use
it, so pip users get the newest versions allowed by `pyproject.toml`.

To change a dependency:

1. Edit `pyproject.toml`.

2. Update the lock file (this is the only step that needs uv):

   ```
   make lock
   ```

3. Commit `pyproject.toml` and `uv.lock` together.

CI installs with `uv sync --locked`, which fails if `uv.lock` does not match
`pyproject.toml`.  The same check can be run locally with `make lock-check`.

`make lock` keeps the versions already pinned.  `make lock-upgrade` moves
everything to the newest versions allowed by `pyproject.toml`; run the tests
afterwards.  Different uv versions can produce slightly different lock files,
so unrelated changes in `uv.lock` diffs are usually harmless.

`pandas` is currently capped at `<3.1`.  From pandas 3.1,
`df.loc[:, (bodies, effect)]` in `System.compute_lightcurve` drops the
`effect` column level.  Remove the cap once that is fixed.


Release a new version
---------------------

To release a new version of the package to the PyPI repo, set the new version
`x.y.z` in `src/pryngles/version.py`, commit the change and then:

```
make release
```

It refuses to run if tracked files have uncommitted changes.  Otherwise it
removes any old `dist/` and `build/`, builds the sdist and wheel into
`dist/` and uploads them.  `make build` only builds them (without uv it
also runs `twine check`).

If uv is available it uses `uv build` and `uv publish`; set `UV_PUBLISH_TOKEN`
to a PyPI API token first.  Otherwise it uses `python -m build` and `twine`,
which have to be installed (`python -m pip install build twine`); twine asks
for credentials (use an API token, user name `__token__`) or reads
`~/.pypirc`.  The version currently in the source can be obtained with:

```
python -c "from pryngles.version import version; print(version)"
```

Then tag the released commit and push the tag, where `<remote>` is the remote of
the main repository.  `make release` refuses to run with uncommitted changes,
so `HEAD` is the commit that was built:

```
git tag -a vx.y.z -m "Version x.y.z"
git push <remote> vx.y.z
```

The tag is what ties a release on PyPI to the code it was built from, and a
GitHub release can be created from it.

Release a test version
----------------------

Test versions are uploaded to TestPyPI.  Set the version `x.y.z.w` in
`src/pryngles/version.py`, commit the change and then:

```
make release-test
```

It works like `make release` (same tools and credentials), but uploads to TestPyPI.

Create a virtual environment to test Pryngles
---------------------------------------------

Virtual environments are the ideal place to test if a given version of
Pryngles is ready for being released.

You will need the package:

```
python -m pip install virtualenvwrapper
```

Locate the `virtualenvwrapper.sh` script:

```
which virtualenvwrapper.sh
```

For instance the location is `/usr/local/bin/virtualenvwrapper.sh`

Add the following line to .bashrc or .profile:

```
source /usr/local/bin/virtualenvwrapper.sh
```

To create a virtual environment use:

```
mkvirtualenv pryngles-lab
workon pryngles-lab
```

Alternatively, you can work with venv of python:

```
python3 -m venv pryngles-lab
```

Activate it:
```
source pryngles-lab/bin/activate
```

Install Jupyter in the new virtual environment:

```
python -m pip install jupyter
```

Now you need to create a kernelspec for this virtual environment:

```
ipython3 kernel install --user --name=pryngles-lab
```

Edit the `kernel.json` file to point to the virtual environment:

```
emacs -nw /Users/jorgezuluagacallejas/Library/Jupyter/kernels/pryngles-lab/kernel.json
```

And change the first variable of the `argv` placing there the
directory of the virtual environment:

```
{
 "argv": [
  "/Users/jorgezuluagacallejas/.virtualenvs/pryngles-lab/bin/python",
  "-m",
  "ipykernel_launcher",
  "-f",
  "{connection_file}"
 ],
 "display_name": "pryngles-lab",
 "language": "python",
 "metadata": {
  "debugger": true
 }
}
```

Now you can start jupyter in the new virtual environment and when
running a given Notebook you must recall to switch kernel.

To remove a virtualenvironment use:

```
rmvirtualenv pryngles-lab
```

Alternatively you can use `virtualenv`.

```
virtualenv pryngles-lab
```

Once created go to that directory and activate the virtual environment:

```
cd pringles-lab
source bin/activate
```

Install pryngles from test repo
-------------------------------

Change to a virtual environment:

```
workon pryngles-lab
```

Install dependencies:

```
python -m pip install rebound scipy ipython matplotlib tqdm dill spiceypy cmasher
```

To install pryngles from the test repo use:

```
python -m pip install --index-url https://test.pypi.org/simple/ pryngles==x.y.z.w
```

Install there a new version of pryngles (or update it).  Test if installation was succesful:

```
python -c "from pryngles import *"
```

and test the version installed:

```
python -c "import pryngles as pr;print(pr.version)"
```

To leave the virtual environmente use:

```
deactivate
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

Fuentes
-------

- Virtual Environments in Python: https://janakiev.com/blog/jupyter-virtual-envs/

- Virtual Environments in Python: https://ripon-banik.medium.com/jupyter-notebook-is-unable-to-find-module-in-virtual-environment-fa0725c3f8fd

- Virtual Environments in Python: https://virtualenvwrapper.readthedocs.io/en/latest/

- GitHub: https://git-scm.com/book/en/v2

- Readthedocs: https://docs.readthedocs.io/en/stable/tutorial/
