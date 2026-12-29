"""Home page: animated hero and Supabase login / account creation."""
import streamlit as st

import auth

# st.html strips SVG tags, so the hero art is plain HTML + CSS.
STYLE = """<style>
.ca-hero,.ca-feats{font-family:Inter,ui-sans-serif,system-ui,-apple-system,"Segoe UI",sans-serif}
.ca-hero{position:relative;isolation:isolate;overflow:hidden;display:grid;grid-template-columns:minmax(0,1.05fr) minmax(0,.95fr);gap:28px;align-items:center;padding:46px 48px 42px;border-radius:26px;color:#eaf6f7;background:radial-gradient(120% 140% at 0% 0%,#123f52 0%,#0b2738 46%,#071925 100%);box-shadow:0 26px 60px -30px rgba(4,28,42,.7)}
.ca-hero::before{content:"";position:absolute;inset:0;z-index:-2;pointer-events:none;background-image:linear-gradient(rgba(255,255,255,.05) 1px,transparent 1px),linear-gradient(90deg,rgba(255,255,255,.05) 1px,transparent 1px);background-size:36px 36px;-webkit-mask-image:radial-gradient(85% 95% at 72% 45%,#000 0%,transparent 74%);mask-image:radial-gradient(85% 95% at 72% 45%,#000 0%,transparent 74%)}
.ca-hero::after{content:"";position:absolute;z-index:-1;pointer-events:none;width:470px;height:470px;right:-130px;top:-190px;border-radius:50%;background:radial-gradient(circle,rgba(67,202,187,.34),transparent 66%);animation:ca-drift 12s ease-in-out infinite}
.ca-badge{display:inline-flex;align-items:center;gap:8px;font-size:.76rem;font-weight:600;letter-spacing:.09em;text-transform:uppercase;color:#8ce2d5;border:1px solid rgba(140,226,213,.35);background:rgba(140,226,213,.08);padding:6px 12px;border-radius:999px;animation:ca-rise .7s cubic-bezier(.2,.7,.2,1) both}
.ca-badge i{width:7px;height:7px;border-radius:50%;background:#43cabb;animation:ca-ping 2.2s ease-out infinite}
.ca-hero h1{margin:18px 0 14px;font-size:clamp(2rem,3.3vw,3.05rem);line-height:1.05;letter-spacing:-.04em;font-weight:700;color:#f4fbfc;animation:ca-rise .8s .08s cubic-bezier(.2,.7,.2,1) both}
.ca-hero h1 span{background:linear-gradient(90deg,#8ce2d5,#f0c75e,#8ce2d5);background-size:200% 100%;-webkit-background-clip:text;background-clip:text;-webkit-text-fill-color:transparent;animation:ca-shift 6s ease-in-out infinite alternate}
.ca-hero p{margin:0;font-size:1.02rem;line-height:1.6;color:#b9d3db;max-width:48ch;animation:ca-rise .8s .16s cubic-bezier(.2,.7,.2,1) both}
.ca-chips{display:flex;flex-wrap:wrap;gap:8px;margin-top:22px;animation:ca-rise .8s .24s cubic-bezier(.2,.7,.2,1) both}
.ca-chip{font-size:.8rem;padding:6px 11px;border-radius:999px;background:rgba(255,255,255,.07);border:1px solid rgba(255,255,255,.12);color:#d6e9ee}
.ca-art{display:flex;justify-content:center;animation:ca-rise .9s .18s cubic-bezier(.2,.7,.2,1) both}
.ca-stage{position:relative;width:100%;max-width:420px;aspect-ratio:420/360;margin:0 auto;animation:ca-float 7s ease-in-out infinite}
.ca-glow{position:absolute;left:50%;top:50%;width:84%;aspect-ratio:1;transform:translate(-50%,-50%);border-radius:50%;background:radial-gradient(circle,rgba(67,202,187,.26),rgba(67,202,187,0) 62%);pointer-events:none}
.ca-orbit{position:absolute;inset:0;display:flex;align-items:center;justify-content:center;animation:ca-spin 34s linear infinite}
.ca-o2{animation:ca-spin 22s linear infinite reverse}
.ca-ring{position:relative;border-radius:50%}
.ca-r1{width:64%;aspect-ratio:1;border:1px dashed rgba(140,226,213,.28)}
.ca-r2{width:50%;aspect-ratio:1;border:1px dashed rgba(240,199,94,.26)}
.ca-sat{position:absolute;left:50%;top:-4px;width:8px;height:8px;margin-left:-4px;border-radius:50%;background:#7fe4d6;box-shadow:0 0 12px rgba(67,202,187,.95)}
.ca-gold{top:-3px;width:6px;height:6px;margin-left:-3px;background:#f0c75e;box-shadow:0 0 10px rgba(240,199,94,.9)}
.ca-link{position:absolute;height:2px;margin-top:-1px;transform-origin:0 50%;background-image:repeating-linear-gradient(90deg,currentColor 0 5px,transparent 5px 11px);background-size:11px 2px;animation:ca-march 1.2s linear infinite}
.ca-l1{left:17.6%;top:20%;width:29.9%;transform:rotate(33.7deg);color:#4f8df5}
.ca-l2{left:83.8%;top:42.2%;width:26.9%;transform:rotate(166.7deg);color:#2bb3a5;animation-delay:.3s}
.ca-l3{left:72.9%;top:83.3%;width:28.8%;transform:rotate(225.3deg);color:#e08a2b;animation-delay:.6s}
.ca-l4{left:20.5%;top:78.9%;width:27.7%;transform:rotate(-37deg);color:#a66bf0;animation-delay:.9s}
.ca-breathe{position:absolute;left:47.6%;top:49.4%;width:32%;aspect-ratio:1;margin:-16% 0 0 -16%;border-radius:50%;background:radial-gradient(circle,rgba(67,202,187,.3),transparent 70%);animation:ca-breathe 4.6s ease-in-out infinite}
.ca-hexfill{position:absolute;left:37.6%;top:39.4%;width:20%;height:20%;background:rgba(67,202,187,.09);clip-path:polygon(25% 0,75% 0,100% 50%,75% 100%,25% 100%,0 50%)}
.ca-bond{position:absolute;height:3px;margin-top:-1.5px;border-radius:2px;background:linear-gradient(90deg,#9beadf,#1f8f82);transform-origin:0 50%}
.ca-bd1{left:42.6%;top:39.4%;width:10%;transform:rotate(0deg)}
.ca-bd2{left:42.6%;top:39.4%;width:9.93%;transform:rotate(120.3deg)}
.ca-bd3{left:37.6%;top:49.4%;width:9.93%;transform:rotate(60.3deg)}
.ca-bd4{left:42.6%;top:59.4%;width:10%;transform:rotate(0deg)}
.ca-bd5{left:52.6%;top:59.4%;width:9.93%;transform:rotate(-60.3deg)}
.ca-bd6{left:57.6%;top:49.4%;width:9.93%;transform:rotate(-120.3deg)}
.ca-bd7{left:57.6%;top:49.4%;width:6.4%;transform:rotate(0deg)}
.ca-db{position:absolute;height:2.4px;margin-top:-1.2px;border-radius:2px;background:#7fe4d6;opacity:.9;transform-origin:0 50%}
.ca-db1{left:44.3%;top:42.2%;width:6.6%;transform:rotate(0deg)}
.ca-db2{left:42.1%;top:53.1%;width:6.6%;transform:rotate(60.3deg)}
.ca-db3{left:53.1%;top:52.8%;width:6.6%;transform:rotate(-60.3deg)}
.ca-atom{position:absolute;width:13px;height:13px;margin:-6.5px 0 0 -6.5px;border-radius:50%;background:#dbe7ea}
.ca-a0{left:57.6%;top:49.4%}.ca-a1{left:52.6%;top:39.4%}.ca-a3{left:37.6%;top:49.4%}.ca-a5{left:52.6%;top:59.4%}
.ca-el{position:absolute;width:21px;height:21px;margin:-10.5px 0 0 -10.5px;border-radius:50%;border:1.6px solid #f4fbfc;display:flex;align-items:center;justify-content:center;font:700 10px system-ui,sans-serif;color:#fff;box-shadow:0 0 14px rgba(0,0,0,.35)}
.ca-en{left:42.6%;top:39.4%;background:#2563eb}
.ca-eo{left:42.6%;top:59.4%;background:#dc2626}
.ca-eo2{left:64%;top:49.4%;background:#dc2626}
.ca-node{position:absolute;width:0;height:0;color:#4f8df5}
.ca-n1{left:17.6%;top:20%}.ca-n2{left:83.8%;top:42.2%;color:#2bb3a5}.ca-n3{left:72.9%;top:83.3%;color:#e08a2b}.ca-n4{left:20.5%;top:78.9%;color:#a66bf0}
.ca-halo{position:absolute;left:-16px;top:-16px;width:32px;height:32px;border-radius:50%;border:1.5px solid currentColor;animation:ca-pulse 2.8s ease-out infinite}
.ca-n2 .ca-halo{animation-delay:.7s}.ca-n3 .ca-halo{animation-delay:1.4s}.ca-n4 .ca-halo{animation-delay:2.1s}
.ca-core{position:absolute;left:-10px;top:-10px;width:20px;height:20px;border-radius:50%;background:#0d2c42;border:2px solid currentColor}
.ca-core::after{content:"";position:absolute;left:50%;top:50%;width:7px;height:7px;margin:-3.5px 0 0 -3.5px;border-radius:50%;background:currentColor;filter:brightness(1.7)}
.ca-tag{position:absolute;white-space:nowrap;font-size:11px;font-weight:600;color:rgba(214,233,238,.88)}
.ca-n1 .ca-tag{left:17px;top:-7px}
.ca-n2 .ca-tag{left:0;top:-32px;transform:translateX(-50%)}
.ca-n3 .ca-tag{left:0;top:22px;transform:translateX(-50%)}
.ca-n4 .ca-tag{left:0;top:22px;transform:translateX(-50%)}
.ca-float{position:absolute;top:3%;right:0;animation:ca-float 5.5s 1.1s ease-in-out infinite}
.ca-pop{position:relative;padding:9px 12px 10px;border-radius:12px;background:rgba(6,28,40,.9);border:1px solid rgba(140,226,213,.4);box-shadow:0 14px 30px -16px rgba(0,0,0,.7);white-space:nowrap;animation:ca-rise .8s .5s cubic-bezier(.2,.7,.2,1) both}
.ca-pk{display:flex;align-items:center;gap:6px;font-size:9px;font-weight:700;letter-spacing:.11em;color:#8ce2d5}
.ca-pk i{width:7px;height:7px;border-radius:50%;background:#43cabb}
.ca-pop b{display:block;margin-top:4px;font-size:12.5px;font-weight:600;color:#f2fbfc}
.ca-bob{position:absolute;width:5px;height:5px;border-radius:50%;background:#7fe4d6;opacity:.65;animation:ca-float 4.8s ease-in-out infinite}
.ca-b1{left:12%;top:50%}
.ca-b2{left:93%;top:64%;width:4px;height:4px;background:#f0c75e;opacity:.8;animation-delay:1.5s;animation-duration:5.8s}
.ca-b3{left:33%;top:92%;width:4px;height:4px;opacity:.5;animation-delay:2.3s;animation-duration:6.8s}
@keyframes ca-rise{from{opacity:0;transform:translateY(16px)}to{opacity:1;transform:translateY(0)}}
@keyframes ca-float{0%,100%{transform:translateY(0)}50%{transform:translateY(-9px)}}
@keyframes ca-drift{0%,100%{transform:translate(0,0) scale(1)}50%{transform:translate(-26px,22px) scale(1.1)}}
@keyframes ca-spin{to{transform:rotate(360deg)}}
@keyframes ca-march{to{background-position:11px 0}}
@keyframes ca-pulse{0%{transform:scale(.8);opacity:.9}70%,100%{transform:scale(1.7);opacity:0}}
@keyframes ca-ping{0%{box-shadow:0 0 0 0 rgba(67,202,187,.65)}70%{box-shadow:0 0 0 9px rgba(67,202,187,0)}100%{box-shadow:0 0 0 0 rgba(67,202,187,0)}}
@keyframes ca-shift{to{background-position:100% 0}}
@keyframes ca-breathe{0%,100%{transform:scale(.92);opacity:.5}50%{transform:scale(1.08);opacity:1}}
.ca-kicker{font-size:.76rem;font-weight:700;letter-spacing:.12em;text-transform:uppercase;opacity:.62;margin:8px 0 12px;animation:ca-rise .7s both}
.ca-feats{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:12px}
.ca-feat{border:1px solid rgba(128,160,170,.28);border-radius:16px;padding:16px;background:rgba(0,134,120,.05);animation:ca-rise .7s both}
.ca-feat:nth-child(1){animation-delay:.1s}.ca-feat:nth-child(2){animation-delay:.18s}.ca-feat:nth-child(3){animation-delay:.26s}.ca-feat:nth-child(4){animation-delay:.34s}
.ca-ico{display:inline-flex;width:30px;height:30px;align-items:center;justify-content:center;border-radius:9px;background:rgba(0,134,120,.16);color:#0d9488;font-size:15px;margin-bottom:10px}
.ca-feat b{display:block;font-size:.98rem;letter-spacing:-.01em;margin-bottom:4px}
.ca-feat p{margin:0;font-size:.86rem;line-height:1.5;opacity:.76}
.st-key-home-auth{border-radius:20px}
.st-key-home-auth h3{margin-top:0;letter-spacing:-.02em}
@media (max-width:820px){.ca-hero{grid-template-columns:1fr;padding:30px 24px}.ca-art{padding:0 4px}.ca-stage{max-width:330px}.st-key-home-grid [data-testid="stHorizontalBlock"]{flex-wrap:wrap;gap:1rem}.st-key-home-grid [data-testid="stColumn"]{flex:1 1 100%;width:100%;min-width:100%}}
@media (max-width:640px){.ca-feats{grid-template-columns:1fr}}
@media (prefers-reduced-motion:reduce){.ca-hero *,.ca-feats *,.ca-kicker{animation:none !important}}
</style>"""

HERO = """<div class="ca-hero">
<div>
<span class="ca-badge"><i></i>PLIP 3.0.2 · protein–ligand contacts</span>
<h1>See how a ligand <span>holds</span> its protein.</h1>
<p>Upload a topology and a trajectory. The tool finds the PLIP contacts, filters them, and shows them as a 2D map, a 3D pocket, a heatmap and a timeline.</p>
<div class="ca-chips"><span class="ca-chip">2D contact map</span><span class="ca-chip">3D pocket</span><span class="ca-chip">Heatmap</span><span class="ca-chip">Timeline</span><span class="ca-chip">PyMOL export</span></div>
</div>
<div class="ca-art" aria-hidden="true">
<div class="ca-stage">
<div class="ca-glow"></div>
<div class="ca-orbit"><div class="ca-ring ca-r1"><i class="ca-sat"></i></div></div>
<div class="ca-orbit ca-o2"><div class="ca-ring ca-r2"><i class="ca-sat ca-gold"></i></div></div>
<div class="ca-link ca-l1"></div><div class="ca-link ca-l2"></div><div class="ca-link ca-l3"></div><div class="ca-link ca-l4"></div>
<div class="ca-breathe"></div>
<div class="ca-hexfill"></div>
<div class="ca-bond ca-bd1"></div><div class="ca-bond ca-bd2"></div><div class="ca-bond ca-bd3"></div><div class="ca-bond ca-bd4"></div><div class="ca-bond ca-bd5"></div><div class="ca-bond ca-bd6"></div><div class="ca-bond ca-bd7"></div>
<div class="ca-db ca-db1"></div><div class="ca-db ca-db2"></div><div class="ca-db ca-db3"></div>
<div class="ca-atom ca-a0"></div><div class="ca-atom ca-a1"></div><div class="ca-atom ca-a3"></div><div class="ca-atom ca-a5"></div>
<div class="ca-el ca-en">N</div><div class="ca-el ca-eo">O</div><div class="ca-el ca-eo2">O</div>
<div class="ca-node ca-n1"><i class="ca-halo"></i><i class="ca-core"></i><span class="ca-tag">PHE 331</span></div>
<div class="ca-node ca-n2"><i class="ca-halo"></i><i class="ca-core"></i><span class="ca-tag">TRP 279</span></div>
<div class="ca-node ca-n3"><i class="ca-halo"></i><i class="ca-core"></i><span class="ca-tag">SER 203</span></div>
<div class="ca-node ca-n4"><i class="ca-halo"></i><i class="ca-core"></i><span class="ca-tag">TYR 121</span></div>
<div class="ca-float"><div class="ca-pop"><span class="ca-pk"><i></i>HYDROPHOBIC</span><b>PHE 331 · C12 · 3.52 Å</b></div></div>
<i class="ca-bob ca-b1"></i><i class="ca-bob ca-b2"></i><i class="ca-bob ca-b3"></i>
</div>
</div>
</div>"""

FEATURES = """<div class="ca-kicker">One run, four views</div>
<div class="ca-feats">
<div class="ca-feat"><span class="ca-ico">◈</span><b>2D contact map</b><p>Residues, ligand sites, PLIP distances and occupancy in one view. Hover a contact to see the frames.</p></div>
<div class="ca-feat"><span class="ca-ico">⬡</span><b>3D pocket</b><p>Rotate the binding site, change the protein style, and download a PyMOL scene.</p></div>
<div class="ca-feat"><span class="ca-ico">▦</span><b>Heatmap and timeline</b><p>See which contacts stay, when they appear, and how the distance changes.</p></div>
<div class="ca-feat"><span class="ca-ico">↧</span><b>Ready exports</b><p>SVG, PNG, PDF, CSV and JSON. The bundled 1EVE demo opens with no upload.</p></div>
</div>"""

SETUP = """SUPABASE_URL = "https://your-project.supabase.co"
SUPABASE_ANON_KEY = "your anon / publishable key\""""


def _submit_login(email, password):
    email = email.strip().lower()
    if not email or "@" not in email:
        st.error("Enter a valid email address.")
    elif not password:
        st.error("Enter your password.")
    else:
        try:
            session = auth.log_in(email, password)
        except auth.AuthError as exc:
            st.error(str(exc))
        else:
            st.session_state.auth = session
            st.rerun()


def _submit_signup(email, password, confirm):
    email = email.strip().lower()
    if not email or "@" not in email:
        st.error("Enter a valid email address.")
    elif len(password) < 8:
        st.error("Use a password with at least 8 characters.")
    elif password != confirm:
        st.error("The two passwords do not match.")
    else:
        try:
            session = auth.sign_up(email, password)
        except auth.AuthError as exc:
            st.error(str(exc))
        else:
            if session:
                st.session_state.auth = session
                st.rerun()
            else:
                st.success("Account created. Open the link in your email to confirm it, then log in here.")


def render():
    st.html(STYLE)
    st.html(HERO)
    with st.container(key="home-grid"):
        left, right = st.columns([1.2, 0.9], gap="large")
        with left:
            st.html(FEATURES)
        with right:
            with st.container(border=True, key="home-auth"):
                if not auth.enabled():
                    st.subheader("Sign-in is not set up")
                    st.caption("Add these secrets to the app, then reload the page. In Streamlit Cloud: "
                               "App settings → Secrets. Use the anon (publishable) key, not the service_role key.")
                    st.code(SETUP, language="toml")
                    return
                st.subheader("Open the contact explorer")
                st.caption("Log in to your account, or create one with your email.")
                login, signup = st.tabs(["Log in", "Create account"])
                with login:
                    with st.form("login_form", border=False):
                        email = st.text_input("Email", key="login_email", placeholder="you@example.com",
                                              autocomplete="email")
                        password = st.text_input("Password", type="password", key="login_password",
                                                 autocomplete="current-password")
                        if st.form_submit_button("Log in", key="login_submit", type="primary", width="stretch"):
                            _submit_login(email, password)
                with signup:
                    with st.form("signup_form", border=False):
                        email = st.text_input("Email", key="signup_email", placeholder="you@example.com",
                                              autocomplete="email")
                        password = st.text_input("Password", type="password", key="signup_password",
                                                 autocomplete="new-password", help="At least 8 characters.")
                        confirm = st.text_input("Confirm password", type="password", key="signup_confirm",
                                                autocomplete="new-password")
                        if st.form_submit_button("Create account", key="signup_submit", width="stretch"):
                            _submit_signup(email, password, confirm)
