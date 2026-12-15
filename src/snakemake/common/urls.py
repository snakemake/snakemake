import re

# The user information ends at the last @ of the authority (as in urllib.parse),
# since a password can contain an unencoded @.
_URL_USERINFO = re.compile(r"^(?P<scheme>[A-Za-z][A-Za-z0-9+.-]*://)[^/?#]*@")


def _redact_query_param(param: str) -> str:
    key, eq, _ = param.partition("=")
    if eq:
        return f"{key}=***"
    return "***" if param else param


def redact_url_secrets(url: str) -> str:
    """Replace the user information (e.g. user:password) and all query values
    (e.g. tokens) of the complete URL."""
    # Strip outer whitespace, since the pattern must match at the start.
    url = _URL_USERINFO.sub(r"\g<scheme>***@", url.strip())
    base, sep, rest = url.partition("?")
    if not sep:
        return url
    query, hash_sep, fragment = rest.partition("#")
    query = "&".join(_redact_query_param(param) for param in query.split("&"))
    return f"{base}?{query}{hash_sep}{fragment}"
