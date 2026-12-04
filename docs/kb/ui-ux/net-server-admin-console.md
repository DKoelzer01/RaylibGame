---
id: ui-ux.net-server-admin-console
title: Running a server - menu hosting, the dedicated server console, admin roles, chat commands
kind: subsystem
area: ui-ux
topics: [multiplayer, server, admin, chat, console]
sources: [src/space/hostprocess.h, src/space/serverconsole.h, src/space/serveradmin.h, src/space/commandline.h, src/space/hostserver.h, tests/scenarios/ui_chat_history.cpp, "#326", "#341", "#345", "#823", "#2691"]
paths: [src/space/hostprocess.h, src/space/serverconsole.h, src/space/serverconsole.cpp, src/space/serveradmin.h, src/space/serveradmin.cpp, src/space/commandline.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
**Menu hosting (`hostprocess.h`, #341):** "Host a world" does not host in the game's process. It starts this exe again as a headless dedicated server (`--server <cfg>`) in a child process and joins it over loopback. The child's stdin is a pipe (`stop` saves and ends it); a kill-on-close job object ends it with the game; Windows only. `HostProcess_Start(configPath, logPath, error)`, `HostProcess_PortFree(port)`, `HostProcess_Running()`, `HostProcess_Stop(seconds)`. So the host's player is an ordinary client (`gNetRole == Client`).

**Dedicated server (`serverconsole.h`, #326):** `game.exe --server [server.cfg]` = `--host` from a config file with a stdin console, a log file and a clean shutdown. `server.cfg` is `key = value`: `save` (default `server/world.sav`), `port` (27015), `max_players` (8), `password`, `autosave_minutes` (30), `motd`, `seed`, `log` (`server/server.log`), `idle_pause_seconds` (60, #2691: an empty server pauses; the clock and factory catch up at the first connection). A missing file is written with defaults; later command-line flags override. Console commands: `help`, `status`, `list`, `save`, `say <text>`, `kick <name> [reason]`, `stop`. Stop, Ctrl+C, a closed console, logoff, SIGTERM and SIGINT all save, tell clients "server closed" and exit. `ServerConsole_Start` reads stdin on its own thread; the main loop takes lines with `ServerConsole_Next` (non-blocking). Other calls: `ServerConfig_Load`, `ServerLog_Start`, `ServerShutdown_Install/Request/Requested/Done`, `ServerExit(code)`.

**Admin (`serveradmin.h`, #345):** `AdminRole { Player, Op, Owner }`, bound to the player's UUID (`settings.playerUuid`, sent in `Hello`), not the name. State in `<save dir>/admin.txt`, audit in `<save dir>/audit.log`. Commands, from the console or from an op in chat: `op`, `deop`, `ops`, `ban NAME [reason]`, `unban`, `banip IP [reason]`, `unbanip`, `bans`, `whitelist on|off|add NAME|remove NAME|list`; `owner NAME [UUID]` only from the console. `Admin_Load(dir)`, `Admin_RoleOf(name, uuid)`, `Admin_CheckJoin(name, ip, why, uuid)`, `Admin_Command(line, by, reply, byUuid)`, `Admin_SetHostOwner(uuid)` (a menu-hosted game's player is always owner). Self test `game.exe --test-server-admin`.

**Host hooks the server shell uses:** `Host_SetJoinCheck`, `Host_SetChatHandler`, `Host_SetEventHook`, `Host_Kick`, `Host_Say(text, fromSession, toSession)`, `Host_SetMotd`, `Host_ListPlayers` (`HostPlayer { session, name, online, address, uuid }`).

**Chat and commands (`commandline.h`, #823):** Enter (`Act::Chat`) or `/` opens one line. Single player: lines starting with `/` run here (`CommandLine_Run`: `/help`, `/gamemode creative|survival`, ...), history of up to 200 lines (`CommandLine_HistoryCount/HistoryLine`). Joined: every line goes to the server as `NetMsg::Chat` (guard 1.5 a second, burst 6), which treats it as chat or a command it allows; the client keeps the last 64 lines. Tests use `CommandLine_Submit(line)` and `CommandLine_TestOpen(text)` (scenario `ui/chat-history`). A full chat box is issue #342 (not checked).

A new server command goes in `Admin_Command` or the console's command list, not in a new message.
