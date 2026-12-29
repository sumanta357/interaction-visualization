"""Email/password accounts through Supabase Auth.

Read the project URL and anon (publishable) key from Streamlit secrets or the
environment. Never use the service_role key in this app.

    SUPABASE_URL = "https://your-project.supabase.co"
    SUPABASE_ANON_KEY = "your anon key"

Calls Supabase's Auth REST API directly, the same endpoints python-api/supabase_auth.py uses.
"""
import os
import time

import requests
import streamlit as st

TIMEOUT = 15


class AuthError(Exception):
    """A Supabase request failed. The message is safe to show to the user."""


def _setting(name):
    try:
        value = st.secrets.get(name)
    except Exception:  # no secrets file on a local run
        value = None
    return str(value or os.environ.get(name, "")).strip()


def enabled():
    return bool(_setting("SUPABASE_URL") and _setting("SUPABASE_ANON_KEY"))


def _post(path, body, token=None, params=None):
    headers = {"apikey": _setting("SUPABASE_ANON_KEY"), "Content-Type": "application/json"}
    if token:
        headers["Authorization"] = f"Bearer {token}"
    try:
        resp = requests.post(f"{_setting('SUPABASE_URL').rstrip('/')}/auth/v1/{path}",
                             json=body, headers=headers, params=params, timeout=TIMEOUT)
    except requests.RequestException:
        raise AuthError("Could not reach the sign-in service. Check your connection and try again.") from None
    try:
        data = resp.json()
    except ValueError:
        data = {}
    if resp.status_code >= 400:
        raise AuthError(_message(data if isinstance(data, dict) else {}, resp.status_code))
    return data if isinstance(data, dict) else {}


def _message(data, status):
    text = str(data.get("msg") or data.get("error_description") or data.get("error") or data.get("message") or "")
    lowered = text.lower()
    if "invalid login credentials" in lowered:
        return "Wrong email or password."
    if "email not confirmed" in lowered:
        return "Confirm your email address before you log in. Check your inbox for the link."
    if "already registered" in lowered or "already exists" in lowered or "already been registered" in lowered:
        return "An account with this email already exists. Log in instead."
    if "rate limit" in lowered or "too many" in lowered or status == 429:
        return "Too many attempts. Wait a minute and try again."
    if "password" in lowered:
        return "Password is too weak. Use at least 8 characters."
    if "email" in lowered and ("invalid" in lowered or "validate" in lowered or "format" in lowered):
        return "Enter a valid email address."
    if "signups not allowed" in lowered or ("signup" in lowered and "disabled" in lowered):
        return "New accounts are turned off for this project."
    return text[:160] or "Could not complete the request. Try again."


def _session(data):
    user = data.get("user") if isinstance(data.get("user"), dict) else data
    email = str(user.get("email") or "").strip().lower()
    token = data.get("access_token")
    if not token or not email:
        return None
    return {"access_token": token, "refresh_token": data.get("refresh_token") or "", "email": email,
            "expires_at": time.time() + int(data.get("expires_in") or 3600)}


def sign_up(email, password):
    """Create the account. Returns a session, or None while email confirmation is pending."""
    data = _post("signup", {"email": email, "password": password})
    if data.get("identities") == []:
        raise AuthError("An account with this email already exists. Log in instead.")
    return _session(data)


def log_in(email, password):
    session = _session(_post("token", {"email": email, "password": password}, params={"grant_type": "password"}))
    if not session:
        raise AuthError("Could not complete the request. Try again.")
    return session


def current_user():
    """Email of the signed-in user, or None. Refreshes an expired token once."""
    session = st.session_state.get("auth")
    if not isinstance(session, dict) or not session.get("email"):
        return None
    if session.get("expires_at", 0) - 60 > time.time():
        return session["email"]
    if not session.get("refresh_token") or not enabled():
        st.session_state.pop("auth", None)
        return None
    try:
        data = _post("token", {"refresh_token": session["refresh_token"]}, params={"grant_type": "refresh_token"})
        refreshed = _session(data)
    except AuthError:
        refreshed = None
    if not refreshed:
        st.session_state.pop("auth", None)
        return None
    st.session_state["auth"] = refreshed
    return refreshed["email"]


def log_out():
    """Clear the local session and, best effort, tell Supabase to drop it."""
    session = st.session_state.pop("auth", None)
    if session and enabled():
        try:
            _post("logout", {}, token=session.get("access_token"))
        except AuthError:
            pass  # Local state is gone; the access token expires on its own.
