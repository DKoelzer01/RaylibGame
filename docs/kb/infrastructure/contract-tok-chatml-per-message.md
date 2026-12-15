---
id: infrastructure.contract-tok-chatml-per-message
title: "Tok_ChatML builds the ChatML prompt per message: im_start, encoded role+newline+content, im_end, newline"
kind: contract
area: infrastructure
topics: [llm, tokenizer, chatml]
sources: ["src/engine/llm/llm_chat.cpp", "src/engine/llm/llm_tokenizer.h"]
paths: [src/engine/llm/llm_chat.cpp, src/engine/llm/llm_tokenizer.h]
confidence: code-verified
verified: 2026-12-15 81c9f940 kb-infra-cards-3893zy
status: draft
supersedes: []
---
Tok_ChatML (src/engine/llm/llm_chat.cpp) builds the ChatML prompt per message: for each message it pushes the <|im_start|> id, Tok_Encode's msg.role + "\n" + msg.content with parseSpecial false, pushes the <|im_end|> id, then Tok_Encode's "\n" with parseSpecial false. With addGenerationPrompt it appends the <|im_start|> id plus Tok_Encode("assistant\n") once, after the message loop. It fails with "bad role" for any role other than system, user or assistant, and with "no chat tokens" when the vocabulary lacks <|im_start|> or <|im_end|>. *ids is untouched on failure: the ids are collected in a local vector and appended to *ids only after the loop completes. Special-token text inside content encodes as ordinary characters because Tok_Encode runs with parseSpecial false.
