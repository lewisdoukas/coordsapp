# Αντιγράψτε αυτό το περιεχόμενο στο αρχείο WSGI της PythonAnywhere
# (Web > "WSGI configuration file", π.χ. /var/www/USERNAME_pythonanywhere_com_wsgi.py)
# και αλλάξτε το USERNAME με το δικό σας όνομα χρήστη.
import sys

path = '/home/USERNAME/coordsapp'
if path not in sys.path:
    sys.path.insert(0, path)

from app import app as application  # noqa: E402
