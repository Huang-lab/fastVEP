//! `fastvep web` has no login and lets every client replace the gene model that all of them are
//! answered against, so nobody else is to reach it unless the user says so.

use std::io::{BufRead, BufReader, Read, Write};
use std::net::{SocketAddr, TcpStream};
use std::process::{Child, ChildStderr, Command, Stdio};

/// A running `fastvep web`, until the test is done with it.
struct Server {
    child: Child,
    /// What it says before it takes requests.
    banner: String,
    /// Kept open, since the server writes there.
    _stderr: BufReader<ChildStderr>,
}

impl Server {
    fn start(options: &[&str]) -> Self {
        let mut child = Command::new(env!("CARGO_BIN_EXE_fastvep"))
            .args(["web", "--port", "0"])
            .args(options)
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
        let mut stderr = BufReader::new(child.stderr.take().unwrap());
        let mut banner = String::new();
        while !banner.contains("Ctrl+C") {
            let read = stderr.read_line(&mut banner).unwrap();
            assert!(read > 0, "the server ended: {banner}");
        }
        Self {
            child,
            banner,
            _stderr: stderr,
        }
    }

    /// The address in the banner, which is the one of the listener itself.
    fn address(&self) -> SocketAddr {
        let url = self.banner.split("http://").nth(1).unwrap();
        url.split_whitespace().next().unwrap().parse().unwrap()
    }
}

impl Drop for Server {
    fn drop(&mut self) {
        let _ = self.child.kill();
        let _ = self.child.wait();
    }
}

#[test]
fn nobody_else_can_reach_it_unless_asked() {
    let server = Server::start(&[]);
    assert!(server.address().ip().is_loopback(), "{}", server.banner);
    assert!(
        !server.banner.contains("Other machines"),
        "{}",
        server.banner
    );

    let mut stream = TcpStream::connect(server.address()).unwrap();
    stream
        .write_all(b"GET /api/status HTTP/1.1\r\n\r\n")
        .unwrap();
    let mut answer = String::new();
    stream.read_to_string(&mut answer).unwrap();
    assert!(answer.starts_with("HTTP/1.1 200 OK"), "{answer}");
}

#[test]
fn it_says_so_when_others_can() {
    let server = Server::start(&["--bind", "0.0.0.0"]);
    assert!(server.address().ip().is_unspecified(), "{}", server.banner);
    assert!(
        server.banner.contains("Other machines can reach it"),
        "{}",
        server.banner
    );
}
