from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

import auth

ROOT = Path(__file__).resolve().parents[1]
APP = ROOT / "app.py"


class FakeResponse:
    def __init__(self, status, data):
        self.status_code = status
        self._data = data

    def json(self):
        return self._data


def _fake_supabase(monkeypatch):
    """A small Supabase Auth stand-in. Password `secret123` is the only valid login."""
    calls = []

    def post(url, json=None, headers=None, params=None, timeout=None):
        calls.append({"url": url, "json": json, "headers": headers, "params": params})
        grant = (params or {}).get("grant_type")
        if url.endswith("/auth/v1/signup"):
            if json["email"] == "taken@example.com":
                return FakeResponse(200, {"id": "u2", "email": json["email"], "identities": []})
            return FakeResponse(200, {"id": "u1", "email": json["email"], "identities": [{"id": "i1"}]})
        if url.endswith("/auth/v1/token") and grant == "password":
            if json["password"] != "secret123":
                return FakeResponse(400, {"error_code": "invalid_credentials", "msg": "Invalid login credentials"})
            return FakeResponse(200, {"access_token": "access", "refresh_token": "refresh", "expires_in": 3600,
                                      "user": {"email": json["email"]}})
        if url.endswith("/auth/v1/token") and grant == "refresh_token":
            return FakeResponse(200, {"access_token": "new-access", "refresh_token": "new-refresh", "expires_in": 3600,
                                      "user": {"email": "me@example.com"}})
        if url.endswith("/auth/v1/logout"):
            return FakeResponse(204, {})
        raise AssertionError(f"unexpected Supabase call {url} {params}")

    monkeypatch.setattr(auth.requests, "post", post)
    monkeypatch.setenv("SUPABASE_URL", "https://project.supabase.co")
    monkeypatch.setenv("SUPABASE_ANON_KEY", "anon-key")
    return calls


def test_supabase_login_signup_and_logout(monkeypatch):
    calls = _fake_supabase(monkeypatch)
    assert auth.enabled()

    session = auth.log_in("Me@Example.com ", "secret123")
    assert session["email"] == "me@example.com" and session["access_token"] == "access"
    assert session["expires_at"] > 0
    assert calls[-1]["url"] == "https://project.supabase.co/auth/v1/token"
    assert calls[-1]["params"] == {"grant_type": "password"}
    assert calls[-1]["headers"]["apikey"] == "anon-key"

    with pytest.raises(auth.AuthError, match="Wrong email or password"):
        auth.log_in("me@example.com", "wrong")
    # Supabase reports a duplicate signup as a user with no identities.
    with pytest.raises(auth.AuthError, match="already exists"):
        auth.sign_up("taken@example.com", "secret123")
    # No session means Supabase wants the email confirmed first.
    assert auth.sign_up("new@example.com", "secret123") is None

    monkeypatch.setattr(auth.st, "session_state", {"auth": {"email": "me@example.com", "access_token": "access",
                                                             "refresh_token": "refresh", "expires_at": 0}})
    assert auth.current_user() == "me@example.com"
    assert calls[-1]["params"] == {"grant_type": "refresh_token"}
    assert auth.st.session_state["auth"]["access_token"] == "new-access"

    auth.log_out()
    assert "auth" not in auth.st.session_state
    assert calls[-1]["url"] == "https://project.supabase.co/auth/v1/logout"
    assert calls[-1]["headers"]["Authorization"] == "Bearer new-access"


def test_signup_returns_session_when_email_confirmation_is_off(monkeypatch):
    _fake_supabase(monkeypatch)

    def post(url, json=None, headers=None, params=None, timeout=None):
        return FakeResponse(200, {"access_token": "a", "refresh_token": "r", "expires_in": 600,
                                  "user": {"email": json["email"]}})

    monkeypatch.setattr(auth.requests, "post", post)
    session = auth.sign_up("new@example.com", "secret123")
    assert session["email"] == "new@example.com" and session["access_token"] == "a"


def test_home_gate_shows_login_and_create_account(monkeypatch):
    _fake_supabase(monkeypatch)
    ui = AppTest.from_file(str(APP), default_timeout=120).run()
    assert not ui.exception and not ui.error
    assert [t.label for t in ui.tabs] == ["Log in", "Create account"]
    assert not ui.metric  # the tool is behind the gate

    # Mismatched passwords stop the request.
    ui.text_input(key="signup_email").set_value("new@example.com")
    ui.text_input(key="signup_password").set_value("secret123")
    ui.text_input(key="signup_confirm").set_value("other")
    ui.form_submit_button(key="signup_submit").click().run()
    assert ui.error[0].value == "The two passwords do not match."
    assert "auth" not in ui.session_state

    # A new account that needs email confirmation stays on the home page with a hint.
    ui.text_input(key="signup_confirm").set_value("secret123")
    ui.form_submit_button(key="signup_submit").click().run()
    assert not ui.exception and not ui.error
    assert "Check your email" in ui.success[0].value or "link in your email" in ui.success[0].value
    assert "auth" not in ui.session_state

    # A wrong password shows the mapped message; a good one opens the tool.
    ui.text_input(key="login_email").set_value("me@example.com")
    ui.text_input(key="login_password").set_value("wrong")
    ui.form_submit_button(key="login_submit").click().run()
    assert ui.error[0].value == "Wrong email or password."
    ui.text_input(key="login_password").set_value("secret123")
    ui.form_submit_button(key="login_submit").click().run()
    assert not ui.exception and not ui.error
    assert ui.session_state["auth"]["email"] == "me@example.com"
    assert ui.metric  # the contact explorer is now open


def test_home_without_supabase_secrets_shows_setup_note(monkeypatch):
    monkeypatch.delenv("SUPABASE_URL", raising=False)
    monkeypatch.delenv("SUPABASE_ANON_KEY", raising=False)
    monkeypatch.setattr(auth, "_setting", lambda name: "")
    ui = AppTest.from_file(str(APP), default_timeout=120).run()
    assert not ui.exception
    assert "Sign-in is not set up" in [s.value for s in ui.subheader]
    assert not ui.tabs and not ui.metric

