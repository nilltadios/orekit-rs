//! Source tables and streams of casters: a server on this machine gives the answers that one gave to Orekit's `NtripClient` and the port, and what the port makes of them must be what Orekit has made.
use crate::calls;
use crate::tape::{folder, unpacked, Bytes};
use std::collections::BTreeMap;
use std::io::{Read, Write};
use std::net::{Shutdown, TcpListener, TcpStream};
use std::sync::{Arc, Mutex};
use std::time::Duration;

/// Bytes, how long the server waits before them (ms), and whether it leaves the connection open and silent after them.
struct Answer { bytes: Vec<u8>, delay: u64, silent: bool }

type Requests = Arc<Mutex<BTreeMap<String, Vec<String>>>>;

/// Answers the requests for each path one after the other, the last answer again and again.
fn talk(mut s: TcpStream, port: u16, socks: bool, answers: &BTreeMap<String, Vec<Answer>>, requests: &Requests) -> std::io::Result<()> {
    let some = |s: &mut TcpStream, n: usize| { let mut b = vec![0; n]; s.read_exact(&mut b).map(|()| b) };
    if socks {
        let n = some(&mut s, 2)?[1] as usize;
        some(&mut s, n)?;
        s.write_all(&[5, 0])?;
        let kind = some(&mut s, 4)?[3];
        let n = if kind == 1 { 4 } else { some(&mut s, 1)?[0] as usize };
        some(&mut s, n + 2)?;
        s.write_all(&[5, 0, 0, 1, 0, 0, 0, 0, 0, 0])?;
    }
    let mut all = Vec::new();
    while !all.ends_with(b"\r\n\r\n") { let mut b = [0]; if s.read(&mut b)? == 0 { break; } all.push(b[0]); }
    let text: String = all.iter().map(|b| *b as char).collect();
    let lines: Vec<&str> = text.trim_end_matches("\r\n").split("\r\n").collect();
    if lines.len() < 2 { return Ok(()); }
    let path = lines[0].split(' ').nth(1).unwrap().to_string();
    // the order does not count
    let mut request: Vec<&str> = lines.into_iter().filter(|l| !l.starts_with("Proxy-Connection")).collect();
    request.sort_unstable();
    request.dedup();
    let n = {
        let mut requests = requests.lock().unwrap();
        let list = requests.entry(path.clone()).or_default();
        list.push(request.join(" / ").replace(&format!(":{port}"), ":PORT"));
        list.len()
    };
    let place = path.strip_prefix("http://").map_or(path.as_str(), |rest| rest.find('/').map_or("", |i| &rest[i..]));
    let nothing = [Answer { bytes: b"HTTP/1.1 404 Not Found\r\n\r\n".to_vec(), delay: 0, silent: false }];
    let list = answers.get(place).map_or(&nothing[..], |l| l);
    let a = &list[n.min(list.len()) - 1];
    std::thread::sleep(Duration::from_millis(a.delay));
    let size = [7, 100, 1500, 100_000][a.bytes.len() % 4];
    for part in a.bytes.chunks(if a.bytes.len() > 5000 { size.max(1500) } else { size }) { s.write_all(part)?; }
    if a.silent { std::thread::sleep(Duration::from_secs(2)); return Ok(()); }
    // what was not read would reset the connection
    s.shutdown(Shutdown::Write)?;
    let mut rest = [0; 100];
    while s.read(&mut rest)? > 0 {}
    Ok(())
}

/// Lines that say which record of a table cannot be read say less with Orekit.
fn shorter(text: &str) -> String {
    text.lines().map(|l| ["table|table ", "start|table "].into_iter().find(|s| l.starts_with(s) && l[s.len()..].starts_with(|c: char| c.is_ascii_digit())).map_or(l, str::trim_end)).collect::<Vec<_>>().join("\n")
}

#[test]
fn casters() {
    let all = unpacked(&folder(), "casters.gz");
    let mut from = Bytes(&all);
    // leap seconds and the days that the client takes from the Earth orientation, as on the other tapes
    let (leaps, days) = (unpacked(&folder(), "leaps.gz"), unpacked(&folder(), "pieces/c1ad4ba1c7e8a973.gz"));
    let ctx = unsafe { calls::orekit_rs_context_new(leaps.as_ptr(), leaps.len(), days.as_ptr(), days.len(), 0) };
    assert!(!ctx.is_null());
    let mut wrong = Vec::new();
    for _ in 0..from.number() {
        let string = |from: &mut Bytes| String::from_utf8(from.bytes().to_vec()).unwrap();
        let (what, socks, told) = (string(&mut from), from.number() == 1, string(&mut from));
        let answers: BTreeMap<String, Vec<Answer>> = (0..from.number()).map(|_| {
            let path = string(&mut from);
            (path, (0..from.number()).map(|_| Answer { bytes: from.bytes().to_vec(), delay: from.number() as u64, silent: from.number() == 1 }).collect())
        }).collect();
        let (said, mut asked) = (string(&mut from), (0..from.number()).map(|_| { let path = string(&mut from); (path, (0..from.number()).map(|_| string(&mut from)).collect()) }).collect::<BTreeMap<String, Vec<String>>>());
        let socket = TcpListener::bind("127.0.0.1:0").unwrap();
        let port = socket.local_addr().unwrap().port();
        let (answers, requests) = (Arc::new(answers), Requests::default());
        let given = requests.clone();
        std::thread::spawn(move || for s in socket.incoming() {
            let (Ok(s), answers, requests) = (s, answers.clone(), given.clone()) else { return };
            std::thread::spawn(move || talk(s, port, socks, &answers, &requests));
        });
        let told = told.replace("PORT", &port.to_string());
        let here = unsafe {
            let text = calls::ntrip::orekit_rs_ntrip(&*ctx, told.as_ptr(), told.len());
            match *Box::from_raw(text) { Ok(t) | Err(t) => t }
        };
        let mut requests = requests.lock().unwrap().clone();
        // Java sends a password at once when it knows it
        if what == "password" { for list in asked.values_mut().chain(requests.values_mut()) { list.truncate(2); } }
        if said != here && said != shorter(&here) { wrong.push(format!("{what}: Orekit {said}\n  here {here}")); }
        if asked != requests { wrong.push(format!("{what} asks: Orekit {asked:?}\n  here {requests:?}")); }
    }
    unsafe { calls::orekit_rs_context_free(ctx); }
    assert!(wrong.is_empty(), "{} differ\n{}", wrong.len(), wrong[..wrong.len().min(5)].join("\n").chars().take(3000).collect::<String>());
}
