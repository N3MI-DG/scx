// Written for solidcorex. Apache-2.0.
//! The case lab server as the native viewer talks to it (PF5868): a small versioned HTTP API
//! under `/api/v1/`. `version` names the API the server speaks, `cases` gives the case
//! scripts it holds, and `pin` gives its comparison of a case (the solidcore side is computed
//! on the server only: the viewer never contains solidcore).

use scx_lab::json::Json;

/// The server API this viewer speaks: its paths are under `/api/v1/`, and `GET
/// /api/v1/version` answers `{"api":1}`.
pub const API: i64 = 1;

/// The API's root under a server's root.
pub const ROOT: &str = "api/v1";

/// The largest case script taken from a server.
const MOST: usize = 1 << 20;

/// Whether `name` may name a case: letters, digits and underscores (it is also a file name on
/// the server and a part of an address).
#[must_use]
pub fn case_name_ok(name: &str) -> bool {
    !name.is_empty()
        && name.len() <= 100
        && name.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_')
}

/// Checks the server's `version` answer.
///
/// # Errors
///
/// Where it is not the API version this viewer speaks: the server and the viewer are from
/// different publishes.
pub fn version_of(body: &str) -> Result<(), String> {
    let j = Json::parse(body.trim()).map_err(|_| "the server's version is not JSON".to_string())?;
    match j.get("api").and_then(Json::num) {
        Some(v) if v == API as f64 => Ok(()),
        Some(v) => Err(format!(
            "the server speaks case lab API {v}, this viewer speaks {API}: download the current viewer from the server's /download/ page"
        )),
        None => Err("the server named no API version".to_string()),
    }
}

/// The cases of the server's `cases` answer, by name, in its order.
///
/// # Errors
///
/// Where the answer is not a list of named scripts.
pub fn cases_of(body: &str) -> Result<Vec<(String, String)>, String> {
    let j =
        Json::parse(body.trim()).map_err(|_| "the server's case list is not JSON".to_string())?;
    let list = j
        .get("cases")
        .ok_or("the server's answer has no case list")?;
    let mut out = Vec::new();
    for c in list.items() {
        let name = c.get("name").and_then(Json::text).unwrap_or_default();
        let script = c.get("script").and_then(Json::text).unwrap_or_default();
        if !case_name_ok(name) || script.len() > MOST {
            return Err(format!(
                "the server sent a case this viewer refuses: {name:?}"
            ));
        }
        out.push((name.to_string(), script.to_string()));
    }
    if out.is_empty() {
        return Err("the server holds no cases".to_string());
    }
    Ok(out)
}

/// A server's root from the text naming it: its first line, trimmed, `https://` (or
/// `http://` too where `plain_http`: an override for a local server, never the default) and
/// plain URL characters only (it goes to curl as one argument; never a shell).
#[must_use]
pub fn server_of(text: &str, plain_http: bool) -> Option<String> {
    let line = text.lines().next()?.trim().trim_end_matches('/');
    let plain = line
        .bytes()
        .all(|b| b.is_ascii_alphanumeric() || b".-:/_[]".contains(&b));
    (plain && (line.starts_with("https://") || (plain_http && line.starts_with("http://"))))
        .then(|| line.to_string())
}

/// The body of curl's output (`-w "\n%{http_code}"`): the server's answer where its status
/// is 200.
///
/// # Errors
///
/// The status and the server's reason, or that the server did not answer.
pub fn http_body(out: &str) -> Result<&str, String> {
    let (body, status) = out.rsplit_once('\n').unwrap_or(("", out));
    match status.trim() {
        "200" => Ok(body),
        "000" => Err("the lab server did not answer (is the tailnet up?)".to_string()),
        s => Err(format!("the lab server: {s} {}", body.trim())),
    }
}

#[cfg(not(target_arch = "wasm32"))]
mod native {
    use std::sync::Mutex;

    /// The server connected to from the viewer's window, if any.
    static CONNECTED: Mutex<Option<String>> = Mutex::new(None);

    /// The server the viewer starts with: `SCX_LAB_SERVER` (which may name a plain-HTTP
    /// server, for a local one), else the first line of `server.txt` beside the program, else
    /// the one the program was built with (`SCX_LAB_DEFAULT_SERVER` at build time: the lab's
    /// own server, on the tailnet). These two must be HTTPS.
    #[must_use]
    pub fn default_server() -> Option<String> {
        if let Ok(named) = std::env::var("SCX_LAB_SERVER") {
            return super::server_of(&named, true);
        }
        let beside = std::env::current_exe()
            .ok()
            .and_then(|exe| std::fs::read_to_string(exe.parent()?.join("server.txt")).ok());
        if let Some(named) = beside {
            return super::server_of(&named, false);
        }
        option_env!("SCX_LAB_DEFAULT_SERVER").and_then(|s| super::server_of(s, false))
    }

    /// The server the solidcore side is asked of: the one connected to, else the default.
    #[must_use]
    pub fn current() -> Option<String> {
        CONNECTED
            .lock()
            .ok()
            .and_then(|c| c.clone())
            .or_else(default_server)
    }

    /// Records the server connected to (`None`: back to the default).
    pub fn set_connected(root: Option<String>) {
        if let Ok(mut c) = CONNECTED.lock() {
            *c = root;
        }
    }

    /// curl for `url`: no local curl config (`-q`, first), the address as it is, the status
    /// on a last line; on Windows without a console window of its own.
    #[must_use]
    pub fn curl(url: &str, seconds: u32) -> std::process::Command {
        let mut curl = std::process::Command::new("curl");
        curl.args(["-q", "--globoff", "-sS", "--max-time"])
            .arg(seconds.to_string())
            .args(["-w", "\n%{http_code}", "--"])
            .arg(url);
        #[cfg(windows)]
        {
            use std::os::windows::process::CommandExt as _;
            // CREATE_NO_WINDOW
            curl.creation_flags(0x0800_0000);
        }
        curl
    }

    /// `GET root/api/v1/path`: the body of a 200 answer.
    fn get(root: &str, path: &str) -> Result<String, String> {
        let out = curl(&format!("{root}/{}/{path}", super::ROOT), 60)
            .output()
            .map_err(|e| format!("curl did not start: {e}"))?;
        let text = String::from_utf8_lossy(&out.stdout);
        if !out.status.success() {
            return Err(format!(
                "curl exit {:?}: {}",
                out.status.code(),
                String::from_utf8_lossy(&out.stderr).trim()
            ));
        }
        super::http_body(&text).map(str::to_string)
    }

    /// Connects to the server at `root`: checks the API version it speaks and takes the cases
    /// it holds (kept for the life of the program, as the bundled ones are).
    ///
    /// # Errors
    ///
    /// Where the server does not answer, speaks another API version or sends no cases.
    pub fn connect(root: &str) -> Result<Vec<(&'static str, &'static str)>, String> {
        super::version_of(&get(root, "version")?)?;
        let cases = super::cases_of(&get(root, "cases")?)?;
        Ok(cases
            .into_iter()
            .map(|(n, s)| {
                (
                    &*Box::leak(n.into_boxed_str()),
                    &*Box::leak(s.into_boxed_str()),
                )
            })
            .collect())
    }
}

#[cfg(not(target_arch = "wasm32"))]
pub use native::{connect, curl, current, default_server, set_connected};

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_server_of_another_api_version_is_refused_by_name() {
        assert!(version_of("{\"api\":1}").is_ok());
        assert!(version_of("{\"api\":2}").is_err_and(|e| e.contains("API 2")));
        assert!(version_of("{}").is_err());
        assert!(version_of("<html>").is_err());
    }

    #[test]
    fn a_servers_cases_are_taken_by_name_and_odd_names_refused() {
        let got = cases_of(
            r#"{"api":1,"cases":[{"name":"box_case","script":"x\n"},{"name":"b2","script":""}]}"#,
        );
        assert_eq!(
            got,
            Ok(vec![
                ("box_case".to_string(), "x\n".to_string()),
                ("b2".to_string(), String::new())
            ])
        );
        assert!(cases_of(r#"{"cases":[{"name":"../x","script":""}]}"#).is_err());
        assert!(cases_of(r#"{"cases":[]}"#).is_err());
        assert!(cases_of("{}").is_err());
    }

    #[test]
    fn a_server_is_named_plainly_and_https_unless_overridden() {
        assert_eq!(
            server_of("https://lab.example:8444/\r\nmore", false).as_deref(),
            Some("https://lab.example:8444")
        );
        assert_eq!(server_of("lab.example:8444", true), None);
        assert_eq!(server_of("https://x/ ; rm", true), None);
        assert_eq!(server_of("http://127.0.0.1:8080", false), None);
        assert_eq!(
            server_of("http://127.0.0.1:8080", true).as_deref(),
            Some("http://127.0.0.1:8080")
        );
    }

    #[test]
    fn curls_answer_reads_its_status() {
        assert_eq!(http_body("{}\n200"), Ok("{}"));
        assert!(http_body("\n000").is_err_and(|e| e.contains("did not answer")));
        assert_eq!(
            http_body("no\n404").err().as_deref(),
            Some("the lab server: 404 no")
        );
    }
}
