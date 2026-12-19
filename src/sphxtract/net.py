"""HTTP access to the IRSA services (TAP and the image cutout service).

Only the Python standard library is used, so that the operating system's certificate store is
applied (``ssl.create_default_context``). Some IRSA servers do not send their intermediate
certificate; :func:`complete_chain` then fetches it from the address given in the server
certificate (Authority Information Access), as web browsers do. Verification is never switched
off for data transfers.
"""
import socket
import ssl
import time
import urllib.parse
import urllib.request

IRSA = "https://irsa.ipac.caltech.edu"
USER_AGENT = "sphxtract/0.1"

SSL_CTX = ssl.create_default_context()
SSL_CTX.load_default_certs()
_opener = urllib.request.build_opener(urllib.request.HTTPSHandler(context=SSL_CTX))


def http_get(url, params=None, timeout=120):
    """Open ``url`` (with optional query parameters) and return the response object."""
    if params:
        url = url + "?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    return _opener.open(req, timeout=timeout)


def tap(query, retries=4):
    """Run a synchronous ADQL query on the IRSA TAP service and return the CSV text."""
    for k in range(retries):
        try:
            with http_get(IRSA + "/TAP/sync", {"QUERY": query, "FORMAT": "csv"}) as r:
                return r.read().decode("utf-8")
        except Exception:
            if k == retries - 1:
                raise
            time.sleep(5 * (k + 1))


def complete_chain(host="irsa.ipac.caltech.edu"):
    """Make sure the certificate chain of ``host`` can be verified.

    If verification fails because an intermediate certificate is missing, the intermediate is
    downloaded from the CA Issuers URL of the server certificate and added to the trust context.
    The chain must still end at a root that the operating system trusts. Returns a short report.
    """
    from cryptography import x509
    from cryptography.hazmat.primitives.serialization import Encoding
    from cryptography.x509.oid import AuthorityInformationAccessOID, ExtensionOID

    def verifies():
        try:
            with socket.create_connection((host, 443), timeout=30) as sock:
                with SSL_CTX.wrap_socket(sock, server_hostname=host):
                    return True
        except ssl.SSLCertVerificationError:
            return False

    if verifies():
        return "chain OK"
    # Read the (still untrusted) server certificate only to find its issuer's URL.
    probe = ssl.create_default_context()
    probe.check_hostname = False
    probe.verify_mode = ssl.CERT_NONE
    with socket.create_connection((host, 443), timeout=30) as sock:
        with probe.wrap_socket(sock, server_hostname=host) as ss:
            cert = x509.load_der_x509_certificate(ss.getpeercert(binary_form=True))
    report = [f"server certificate issuer: {cert.issuer.rfc4514_string()}"]
    for _ in range(3):
        try:
            aia = cert.extensions.get_extension_for_oid(ExtensionOID.AUTHORITY_INFORMATION_ACCESS).value
        except x509.ExtensionNotFound:
            break
        urls = [d.access_location.value for d in aia
                if d.access_method == AuthorityInformationAccessOID.CA_ISSUERS]
        if not urls:
            break
        with urllib.request.urlopen(urls[0], timeout=30) as r:
            data = r.read()
        try:
            cert = x509.load_der_x509_certificate(data)
        except ValueError:
            cert = x509.load_pem_x509_certificate(data)
        SSL_CTX.load_verify_locations(cadata=cert.public_bytes(Encoding.PEM).decode())
        report.append(f"added intermediate {cert.subject.rfc4514_string()} from {urls[0]}")
        if verifies():
            report.append("chain OK")
            return "; ".join(report)
    report.append("chain still not verified")
    return "; ".join(report)
