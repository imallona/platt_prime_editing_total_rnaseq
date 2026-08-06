"""Log in to openBIS once and save the session token under ~/.pybis.

The download rules read that token, so this is the only step that asks for a
password.
"""

import argparse
import getpass

from pybis import Openbis


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--url", default="https://openbis-gfb.ethz.ch")
    parser.add_argument("--user", default=None)
    args = parser.parse_args()

    user = args.user or input("openBIS username: ")
    password = getpass.getpass("openBIS password: ")

    openbis = Openbis(args.url)
    openbis.login(user, password, save_token=True)
    print(f"token saved, session active: {openbis.is_session_active()}")


if __name__ == "__main__":
    main()
