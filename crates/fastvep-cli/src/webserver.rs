use anyhow::{Context, Result};
use std::io::{BufRead, BufReader, Read, Write};
use std::net::{IpAddr, TcpListener};
use std::time::Duration;

use fastvep_annotate::AnnotationContext;

const INDEX_HTML: &str = include_str!("../../../web/index.html");

/// Upper bound on an untrusted client's `Content-Length` header. Requests
/// claiming a larger body are rejected before any allocation is attempted.
/// Generous enough for real annotation payloads, bounded enough that a
/// malicious/corrupted header can't force a huge `Vec::with_capacity`.
const MAX_CONTENT_LENGTH: usize = 100 * 1024 * 1024; // 100 MiB

/// Read timeout applied to every accepted connection before any reads
/// happen, so a connected-but-silent client can't hang the (single-
/// threaded, blocking) server indefinitely.
const READ_TIMEOUT: Duration = Duration::from_secs(30);

pub fn run_server(
    bind: IpAddr,
    port: u16,
    gff3: Option<String>,
    fasta: Option<String>,
) -> Result<()> {
    let mut ctx = AnnotationContext::new(
        gff3.as_deref(),
        fasta.as_deref(),
        None, // no SA directory for embedded web server
        5000,
    )?;

    let listener =
        TcpListener::bind((bind, port)).with_context(|| format!("Listening on {bind}:{port}"))?;

    eprintln!(
        "fastVEP web interface running at http://{}",
        listener.local_addr()?
    );
    if !bind.is_loopback() {
        // What one client uploads is what the next variant of every other client is annotated
        // against.
        eprintln!("Other machines can reach it, without a login, and can replace its gene model.");
    }
    eprintln!("Press Ctrl+C to stop.");

    for stream in listener.incoming() {
        match stream {
            Ok(mut stream) => {
                // A connected-but-silent (or slow-drip) client must not be
                // able to hang this single-threaded server forever.
                if let Err(e) = stream.set_read_timeout(Some(READ_TIMEOUT)) {
                    eprintln!("Failed to set read timeout: {}", e);
                }
                if let Err(e) = handle_request(&mut stream, &mut ctx) {
                    eprintln!("Request error: {}", e);
                }
            }
            Err(e) => {
                eprintln!("Connection error: {}", e);
            }
        }
    }

    Ok(())
}

fn send_json(stream: &mut std::net::TcpStream, status: u16, body: &str) -> Result<()> {
    let status_text = match status {
        200 => "OK",
        400 => "Bad Request",
        413 => "Payload Too Large",
        500 => "Internal Server Error",
        _ => "OK",
    };
    let response = format!(
        "HTTP/1.1 {} {}\r\n\
         Content-Type: application/json\r\n\
         Content-Length: {}\r\n\
         Access-Control-Allow-Origin: *\r\n\
         Connection: close\r\n\
         \r\n\
         {}",
        status,
        status_text,
        body.len(),
        body
    );
    stream.write_all(response.as_bytes())?;
    Ok(())
}

fn handle_request(stream: &mut std::net::TcpStream, ctx: &mut AnnotationContext) -> Result<()> {
    let mut reader = BufReader::new(stream.try_clone()?);
    let mut request_line = String::new();
    reader.read_line(&mut request_line)?;

    let parts: Vec<&str> = request_line.split_whitespace().collect();
    let method = parts.first().unwrap_or(&"GET");
    let path = parts.get(1).unwrap_or(&"/");

    // Read headers, extract Content-Length
    let mut content_length: usize = 0;
    loop {
        let mut line = String::new();
        reader.read_line(&mut line)?;
        if line.trim().is_empty() {
            break;
        }
        let lower = line.to_ascii_lowercase();
        if lower.starts_with("content-length:") {
            content_length = lower
                .trim_start_matches("content-length:")
                .trim()
                .parse()
                .unwrap_or(0);
        }
    }

    // Reject an oversized Content-Length up front, before any request
    // handler attempts `vec![0u8; content_length]` — an untrusted client
    // could otherwise claim an enormous body and force a huge allocation.
    if content_length > MAX_CONTENT_LENGTH {
        send_json(
            stream,
            413,
            r#"{"error":"Request body exceeds maximum allowed size"}"#,
        )?;
        return Ok(());
    }

    match (*method, *path) {
        ("GET", "/" | "/index.html") => {
            let response = format!(
                "HTTP/1.1 200 OK\r\n\
                 Content-Type: text/html; charset=utf-8\r\n\
                 Content-Length: {}\r\n\
                 Connection: close\r\n\
                 \r\n\
                 {}",
                INDEX_HTML.len(),
                INDEX_HTML
            );
            stream.write_all(response.as_bytes())?;
        }
        ("GET", "/api/status") => {
            let tr_count = ctx.transcript_provider.transcript_count();
            let status_json = serde_json::json!({
                "status": "ok",
                "backend": true,
                "version": env!("CARGO_PKG_VERSION"),
                "transcripts": tr_count,
                "gff3_source": ctx.gff3_source,
                "has_fasta": ctx.seq_provider.is_some(),
            });
            send_json(stream, 200, &serde_json::to_string(&status_json)?)?;
        }
        ("POST", "/api/upload-gff3") => {
            let mut body = vec![0u8; content_length];
            reader.read_exact(&mut body)?;
            let gff3_text = String::from_utf8_lossy(&body);

            let start = std::time::Instant::now();
            match ctx.update_gff3_text(&gff3_text) {
                Ok((genes, transcripts)) => {
                    let elapsed = start.elapsed().as_millis();
                    let resp = serde_json::json!({
                        "genes": genes,
                        "transcripts": transcripts,
                        "time_ms": elapsed,
                    });
                    send_json(stream, 200, &serde_json::to_string(&resp)?)?;
                }
                Err(e) => {
                    let resp = serde_json::json!({"error": format!("{}", e)});
                    send_json(stream, 500, &serde_json::to_string(&resp)?)?;
                }
            }
        }
        ("POST", "/api/annotate") => {
            let mut body = vec![0u8; content_length];
            reader.read_exact(&mut body)?;
            let body_str = String::from_utf8_lossy(&body);

            let request: serde_json::Value =
                serde_json::from_str(&body_str).unwrap_or_else(|_| serde_json::json!({}));
            let vcf_text = request["vcf"].as_str().unwrap_or("");
            // Deserialized from the body rather than read key by key, so this
            // server and fastvep-web's handler name the six switches from one
            // definition. Unknown keys (`vcf`, `acmg`) are ignored.
            //
            // From a *borrowed* `&Value`: `from_value` takes ownership, so
            // reading six bools out of it meant deep-cloning the whole request
            // on every call to this endpoint - and the request is a VCF, the
            // one field here that can be megabytes.
            let pick_flags =
                fastvep_annotate::pick::pick_flags_from_json(&request).map(|f| f.resolve());

            if vcf_text.is_empty() {
                send_json(stream, 400, r#"{"error":"No VCF data provided"}"#)?;
            } else if let Err(e) = &pick_flags {
                // Not `unwrap_or_default`: all six switches are read in one
                // pass, so a wrong type on any one of them would otherwise
                // discard a correctly spelled sibling and answer 200 with a
                // fully unpicked annotation. fastvep-web's typed handler
                // rejects the same body, and these two are one wire contract.
                let resp = serde_json::json!({
                    "error": format!("Invalid pick option: {}", e)
                });
                send_json(stream, 400, &serde_json::to_string(&resp)?)?;
            } else {
                let pick = pick_flags.unwrap_or(None);
                let start = std::time::Instant::now();
                match ctx.annotate_vcf_text(vcf_text, pick) {
                    Ok(results) => {
                        let elapsed = start.elapsed().as_millis();
                        let resp = serde_json::json!({
                            "results": results,
                            "count": results.len(),
                            "time_ms": elapsed,
                        });
                        send_json(stream, 200, &serde_json::to_string(&resp)?)?;
                    }
                    Err(e) => {
                        let resp = serde_json::json!({"error": format!("{}", e)});
                        send_json(stream, 500, &serde_json::to_string(&resp)?)?;
                    }
                }
            }
        }
        ("OPTIONS", _) => {
            let response = "HTTP/1.1 204 No Content\r\n\
                 Access-Control-Allow-Origin: *\r\n\
                 Access-Control-Allow-Methods: POST, GET, OPTIONS\r\n\
                 Access-Control-Allow-Headers: Content-Type\r\n\
                 Connection: close\r\n\
                 \r\n";
            stream.write_all(response.as_bytes())?;
        }
        _ => {
            let response = "HTTP/1.1 404 Not Found\r\n\
                 Content-Type: text/plain\r\n\
                 Connection: close\r\n\
                 \r\n\
                 404 Not Found";
            stream.write_all(response.as_bytes())?;
        }
    }
    stream.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::net::TcpStream;

    /// Spawn a one-shot server thread that accepts a single connection and
    /// runs `handle_request` on it, returning the thread's join handle and
    /// the address to connect to.
    fn spawn_one_shot_server() -> (std::thread::JoinHandle<()>, std::net::SocketAddr) {
        let listener = TcpListener::bind("127.0.0.1:0").expect("bind ephemeral port");
        let addr = listener.local_addr().unwrap();
        let handle = std::thread::spawn(move || {
            let (mut stream, _) = listener.accept().expect("accept connection");
            let mut ctx = AnnotationContext::new(None, None, None, 5000)
                .expect("build empty AnnotationContext");
            handle_request(&mut stream, &mut ctx).expect("handle_request should not error");
        });
        (handle, addr)
    }

    #[test]
    fn content_length_over_cap_is_rejected_without_allocating() {
        // A Content-Length far beyond MAX_CONTENT_LENGTH must be rejected
        // immediately with a clean error response — and critically, the
        // server must never attempt to read (or allocate for) that many
        // body bytes. We only send the headers and no body at all; if the
        // server tried `vec![0u8; content_length]` + `read_exact`, this test
        // would hang (and eventually fail on the client's read timeout)
        // instead of getting an immediate response.
        let (server, addr) = spawn_one_shot_server();
        let mut client = TcpStream::connect(addr).expect("connect to test server");
        client
            .set_read_timeout(Some(Duration::from_secs(5)))
            .unwrap();

        let huge = MAX_CONTENT_LENGTH + 1;
        let request = format!(
            "POST /api/annotate HTTP/1.1\r\nContent-Length: {}\r\n\r\n",
            huge
        );
        client.write_all(request.as_bytes()).unwrap();

        let mut response = String::new();
        client
            .read_to_string(&mut response)
            .expect("server should respond promptly instead of hanging");

        server.join().expect("server thread should not panic");

        assert!(
            response.starts_with("HTTP/1.1 413"),
            "expected a 413 response, got: {}",
            response
        );
        assert!(response.contains("Request body exceeds maximum allowed size"));
    }

    /// RUSTSEC-2026-0650. With the `raw_value` feature of serde_json, which axum turns on for every
    /// binary built from this workspace, a string under the key below was parsed as JSON of its own,
    /// with a recursion limit of its own. 400 of them inside each other are 1.7 MB, well under
    /// `MAX_CONTENT_LENGTH`, and took the whole process down: an overflow of the stack is not a panic
    /// that a server can catch.
    ///
    /// So this test does not fail on a serde_json before 1.0.157: it aborts the test binary. It says
    /// nothing under `cargo test -p fastvep-cli`, where nothing turns the feature on.
    #[test]
    fn a_nested_request_body_does_not_overflow_the_stack() {
        let mut body = String::from("1");
        for _ in 0..400 {
            let inner = format!("{}{}{}", "[".repeat(120), body, "]".repeat(120));
            // The two characters that a JSON string has to escape, written so that a layer around them
            // does not double their length.
            let escaped = inner.replace('\\', "\\u005c").replace('"', "\\u0022");
            body = format!(r#"{{"$serde_json::private::RawValue":"{escaped}"}}"#);
        }
        assert!(body.len() < MAX_CONTENT_LENGTH);

        let (server, addr) = spawn_one_shot_server();
        let mut client = TcpStream::connect(addr).expect("connect to test server");
        client
            .set_read_timeout(Some(Duration::from_secs(30)))
            .unwrap();
        let head = format!(
            "POST /api/annotate HTTP/1.1\r\nContent-Length: {}\r\n\r\n",
            body.len()
        );
        client.write_all(head.as_bytes()).unwrap();
        client.write_all(body.as_bytes()).unwrap();

        let mut response = String::new();
        client.read_to_string(&mut response).unwrap();
        server.join().expect("server thread should not panic");
        assert!(
            response.starts_with("HTTP/1.1 400"),
            "expected a 400 response, got: {response}"
        );
    }

    #[test]
    fn normal_request_parsing_still_works() {
        // Baseline regression: a well-formed GET request with no body must
        // still be handled exactly as before these hardening changes.
        let (server, addr) = spawn_one_shot_server();
        let mut client = TcpStream::connect(addr).expect("connect to test server");
        client
            .set_read_timeout(Some(Duration::from_secs(5)))
            .unwrap();

        client
            .write_all(b"GET /api/status HTTP/1.1\r\n\r\n")
            .unwrap();

        let mut response = String::new();
        client.read_to_string(&mut response).unwrap();

        server.join().expect("server thread should not panic");

        assert!(
            response.starts_with("HTTP/1.1 200"),
            "expected a 200 response, got: {}",
            response
        );
        assert!(response.contains("\"status\":\"ok\""));
    }
}
