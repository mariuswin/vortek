//! File dialogs: the desktop's own, asked for through the XDG desktop
//! portal over D-Bus (in Rust, no system library needed). The calls block
//! until the user has chosen, so they run on threads of their own.
//!
//! `Ok(None)` is a cancelled dialog; `Err` says why there was none to
//! show, so that the window can say so instead of doing nothing.

use std::path::PathBuf;

use ashpd::desktop::ResponseError;
use ashpd::desktop::file_chooser::{FileFilter, SelectedFiles};

/// STL files for a new case.
pub fn geometry() -> Result<Option<Vec<PathBuf>>, String> {
    let stl = FileFilter::new("STL").glob("*.stl").glob("*.STL").glob("*.stl.gz").glob("*.STL.gz");
    let request = SelectedFiles::open_file()
        .title("Geometry for the new case")
        .accept_label("Add")
        .multiple(true)
        .filter(stl)
        .filter(FileFilter::new("All files").glob("*"));
    chosen(pollster::block_on(async { request.send().await?.response() }))
}

/// A folder.
pub fn folder(title: &str) -> Result<Option<PathBuf>, String> {
    let request = SelectedFiles::open_file().title(title).accept_label("Choose").directory(true);
    let paths = chosen(pollster::block_on(async { request.send().await?.response() }))?;
    Ok(paths.and_then(|p| p.into_iter().next()))
}

fn chosen(response: ashpd::Result<SelectedFiles>) -> Result<Option<Vec<PathBuf>>, String> {
    match response {
        Ok(files) => files.uris().iter().map(|u| file_path(u.as_str())).collect::<Result<Vec<_>, _>>().map(Some),
        Err(ashpd::Error::Response(ResponseError::Cancelled)) => Ok(None),
        Err(e) => {
            Err(format!("no file dialog: {e} (it comes from the desktop's xdg-desktop-portal); type the path instead"))
        }
    }
}

/// The path of a `file://` URI, its %-escapes decoded.
fn file_path(uri: &str) -> Result<PathBuf, String> {
    let rest = uri.strip_prefix("file://").ok_or_else(|| format!("not a local file: {uri}"))?;
    // An empty host, or localhost, before the path.
    let path = &rest[rest.find('/').ok_or_else(|| format!("not a local file: {uri}"))?..];
    let bytes = path.as_bytes();
    let mut out = Vec::with_capacity(bytes.len());
    let mut i = 0;
    while i < bytes.len() {
        let hex = |b: u8| (b as char).to_digit(16).map(|d| d as u8);
        if bytes[i] == b'%'
            && let (Some(h), Some(l)) = (bytes.get(i + 1).and_then(|&b| hex(b)), bytes.get(i + 2).and_then(|&b| hex(b)))
        {
            out.push(16 * h + l);
            i += 3;
        } else {
            out.push(bytes[i]);
            i += 1;
        }
    }
    #[cfg(unix)]
    {
        use std::os::unix::ffi::OsStringExt;
        Ok(PathBuf::from(std::ffi::OsString::from_vec(out)))
    }
    #[cfg(not(unix))]
    {
        Ok(PathBuf::from(String::from_utf8_lossy(&out).into_owned()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The desktop's portal offers file dialogs (no dialog is shown).
    /// Needs a desktop session: `cargo test -p vortek-client -- --ignored`.
    #[test]
    #[ignore]
    fn the_portal_answers() {
        let proxy = pollster::block_on(ashpd::desktop::file_chooser::FileChooserProxy::new())
            .expect("a FileChooser portal on the session bus");
        assert!(proxy.version() >= 1);
    }

    #[test]
    fn uris_become_paths() {
        assert_eq!(file_path("file:///home/a/duct.stl").unwrap(), PathBuf::from("/home/a/duct.stl"));
        assert_eq!(
            file_path("file:///tmp/my%20case/k%C3%BChler.stl").unwrap(),
            PathBuf::from("/tmp/my case/kühler.stl")
        );
        assert_eq!(file_path("file://localhost/x/y.stl").unwrap(), PathBuf::from("/x/y.stl"));
        assert!(file_path("https://example.com/a.stl").is_err());
    }
}
