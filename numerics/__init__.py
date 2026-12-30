"""The programs of numerics/ as one package.  A program imports a module of another directory by its full name, as in
`from numerics.conformal.opt4 import Problem`, and names a file of the tree from ROOT, so that it runs from any
directory."""
import pathlib

ROOT = pathlib.Path(__file__).resolve().parent      # the directory numerics/
